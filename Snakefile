import csv
import tempfile
from urllib.parse import urlencode
from urllib.request import urlopen, urlretrieve
import gzip
import os
from Bio import SeqIO
from Bio.Seq import Seq
from textwrap import dedent

# required to avoid near-simultaneous timestamps that confuse snakemake
shell.prefix("sleep 2; ")

rnaseq_accessions = {
    "sample1": "SRR19520472",
    "sample2": "SRR19520471",
    "sample3": "SRR19520470",
    "sample4": "SRR19520475",
    "sample5": "SRR19520474",
    "sample6": "SRR19520473",
}

chipseq_accessions = {
    "ip_1": "SRR19452849",
    "ip_2": "SRR19452848",
    "ip_3": "SRR19452847",
    "ip_4": "SRR19452855",
    "ip_5": "SRR19452854",
    "ip_6": "SRR19452853",
    "input_1": "SRR19452846",
    "input_2": "SRR19452845",
    "input_3": "SRR19452844",
    "input_4": "SRR19452852",
    "input_5": "SRR19452851",
    "input_6": "SRR19452850",
}

rnaseq_mapped_n_config = dict(small=250000, tiny=10000)
rnaseq_unmapped_n_config = dict(small=1000, tiny=100)
chipseq_mapped_n_config = dict(small=150000, tiny=10000)
chipseq_multimapped_n_config = dict(small=15000, tiny=500)
chipseq_unmapped_n_config = dict(small=1000, tiny=100)


def download_ena_pair(accession, outputs):
    """
    More straightforward than fastq-dump, and gets the gzipped file directly.

    Assumes paired-end accessions.
    """
    query = urlencode(
        dict(
            accession=accession,
            result="read_run",
            fields="run_accession,fastq_ftp",
            format="tsv",
        )
    )
    with urlopen(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?" + query
    ) as response:
        rows = list(
            csv.DictReader(response.read().decode().splitlines(), delimiter="\t")
        )
    if len(rows) != 1 or rows[0]["run_accession"] != accession:
        raise ValueError("Expected one ENA run for " + accession)
    urls = rows[0]["fastq_ftp"].split(";")
    mates = []
    for mate in (1, 2):
        matches = [
            url
            for url in urls
            if url.endswith("/{}_{}.fastq.gz".format(accession, mate))
        ]
        if len(matches) != 1:
            raise ValueError("Expected paired FASTQs for " + accession)
        mates.append("https://" + matches[0])
    for url, destination in zip(mates, outputs):
        urlretrieve(url, str(destination))


rule all:
    input:
        expand(
            "rnaseq_samples/{sample}/{sample}.{prefix}.{paired}.bam",
            sample=rnaseq_accessions.keys(),
            paired=["paired", "single"],
            prefix=["full"],
        )
        + [
            "annotation/dm6.small.refflat",
            "seq/dm6.small.fa.gz",
            "annotation/dm6.small.gtf.gz",
            "seq/dm6.small.transcriptome.fa",
            "LIMIT.bed",
        ]
        + expand(
            "rnaseq_samples/{sample}/{sample}.{size}_R{N}.fastq.gz",
            sample=rnaseq_accessions.keys(),
            N=[1, 2],
            size=["small", "tiny"],
        )
        + expand(
            "rnaseq_samples/{sample}/{sample}.{size}.{r}.sorted.bam",
            size=["small", "tiny"],
            sample=rnaseq_accessions.keys(),
            r=["single", "paired"],
        )
        + expand(
            "chipseq_samples/{sample}/{sample}.{size}_R{N}.fastq.gz",
            size=["small", "tiny"],
            sample=chipseq_accessions.keys(),
            N=[1, 2],
        )
        + expand(
            "chipseq_samples/{sample}/{sample}.{size}.{r}.sorted.bam",
            size=["small", "tiny"],
            sample=chipseq_accessions.keys(),
            r=["single", "paired"],
        ),


# ----------------------------------------------------------------------------
# Create a BED file that will be used to subset GTF and FASTA files
rule limits:
    output:
        "LIMIT.bed",
    resources:
        mem_mb=512,
        runtime=5,
    shell:
        'echo "chr2L	0	1000000	chr2L" > {output}; '
        'echo "chr2R	0	1000000	chr2R" >> {output}; '
        'echo "chr3R	16300000	17300000	chr3R" >> {output}'


# ----------------------------------------------------------------------------
# Download FlyBase GTF
rule prep_gtf:
    output:
        "annotation/dm6.full.gtf",
    resources:
        mem_mb=8192,
        runtime=120,
    shell:
        "wget --no-clobber -q "
        "-O- "
        "https://s3ftp.flybase.org/releases/FB2016_03/dmel_r6.11/gtf/dmel-all-r6.11.gtf.gz > tmp.gtf.gz "
        "&& zcat tmp.gtf.gz "
        "| bedtools sort -i stdin "
        "| grep exon "
        """| awk '{{print "chr"$0}}'  > {output} """
        "&& rm tmp.gtf.gz "


# ----------------------------------------------------------------------------
# Subset GTF based on limits
rule prep_small_gtf:
    input:
        gtf=rules.prep_gtf.output[0],
        limit=rules.limits.output[0],
    output:
        "annotation/dm6.small.gtf",
    resources:
        mem_mb=2048,
        runtime=30,
    run:
        # LIMIT.bed has one interval per chromosome. Keep all the annotations
        # in the region and subtract the zero-based interval start from both
        # GTF coordinates. This way, the coordinates will match the trimmed
        # fasta.
        with open(input.limit) as bed:
            intervals = {
                fields[0]: (int(fields[1]), int(fields[2]))
                for fields in (line.split() for line in bed)
            }
        with open(input.gtf) as fin, open(output[0], "w") as fout:
            for line in fin:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if fields[0] not in intervals:
                    continue
                start, end = intervals[fields[0]]
                left, right = int(fields[3]), int(fields[4])
                if start < left <= right <= end:
                    fields[3], fields[4] = str(left - start), str(right - start)
                    fout.write("\t".join(fields) + "\n")


# ----------------------------------------------------------------------------
# Download Flybase transcriptome FASTA
rule prep_transcriptome:
    input:
        rules.prep_gtf.output,
    output:
        "seq/dm6.full.transcriptome.fa",
    resources:
        mem_mb=2048,
        runtime=120,
    shell:
        "wget --no-clobber -q "
        "-O- "
        "https://s3ftp.flybase.org/releases/FB2016_03/dmel_r6.11/fasta/dmel-all-transcript-r6.11.fasta.gz "
        "| gzip -d -c > {output} "


# ----------------------------------------------------------------------------
# Extract transcriptome using the compact genome and shifted GTF
rule prep_small_transcriptome:
    input:
        gtf=rules.prep_small_gtf.output,
        fasta="seq/dm6.small.fa",
    output:
        "seq/dm6.small.transcriptome.fa",
    resources:
        mem_mb=4096,
        runtime=60,
    shell:
        "gffread {input.gtf} -g {input.fasta} -w {output}"


# ----------------------------------------------------------------------------
# Convert small GTF to refflat
rule gtftorefflat:
    input:
        rules.prep_small_gtf.output,
    output:
        "annotation/dm6.small.refflat",
    resources:
        mem_mb=2048,
        runtime=30,
    shell:
        "gtfToGenePred {input} {output}.tmp "
        "&& paste <(cut -f1 {output}.tmp) {output}.tmp > {output} "
        "&& rm {output}.tmp"


# ----------------------------------------------------------------------------
# Download full fasta
rule prep_fasta:
    input:
        rules.limits.output,
    output:
        "seq/dm6.full.fa",
    resources:
        mem_mb=2048,
        runtime=120,
    shell:
        "wget --no-clobber -q "
        "-O- https://s3ftp.flybase.org/releases/FB2016_03/dmel_r6.11/fasta/dmel-all-chromosome-r6.11.fasta.gz "
        "| gunzip -c "
        '| sed "s/>/>chr/g" > {output} '


# ----------------------------------------------------------------------------
# Subset genome fasta
rule prep_small_fasta:
    input:
        fasta=rules.prep_fasta.output[0],
        limits=rules.limits.output[0],
    output:
        "seq/dm6.small.fa",
    resources:
        mem_mb=2048,
        runtime=30,
    run:
        with open(input.limits) as bed:
            intervals = {
                fields[0]: (int(fields[1]), int(fields[2]))
                for fields in (line.split() for line in bed)
            }
        with open(output[0], "w") as fout:
            for rec in SeqIO.parse(str(input.fasta), "fasta"):
                if rec.id in intervals:
                    start, end = intervals[rec.id]
                    rec.seq = rec.seq[start:end]
                    rec.description = ""
                    SeqIO.write(rec, fout, "fasta")


rule gzipped_small_fasta:
    input:
        "seq/dm6.small.fa",
    output:
        "seq/dm6.small.fa.gz",
    resources:
        mem_mb=512,
        runtime=5,
    shell:
        "gzip -c {input} > {output}"


rule download_rnaseq_fastqs:
    output:
        fastq_R1="rnaseq_samples/{sample}/{sample}.full_R1.fastq.gz",
        fastq_R2="rnaseq_samples/{sample}/{sample}.full_R2.fastq.gz",
    resources:
        mem_mb=1024,
        runtime=240,
    run:
        download_ena_pair(rnaseq_accessions[wildcards.sample], output)


rule download_chipseq_fastqs:
    output:
        fastq_R1="chipseq_samples/{sample}/{sample}.full_R1.fastq.gz",
        fastq_R2="chipseq_samples/{sample}/{sample}.full_R2.fastq.gz",
    resources:
        mem_mb=1024,
        runtime=240,
    run:
        download_ena_pair(chipseq_accessions[wildcards.sample], output)


rule download_all_fastqs:
    input:
        expand(
            "chipseq_samples/{sample}/{sample}.full_R{n}.fastq.gz",
            sample=chipseq_accessions.keys(),
            n=[1, 2],
        ),
        expand(
            "rnaseq_samples/{sample}/{sample}.full_R{n}.fastq.gz",
            sample=rnaseq_accessions.keys(),
            n=[1, 2],
        ),


# ----------------------------------------------------------------------------
# HISAT2 index
rule hisat_index:
    input:
        "seq/dm6.{reference}.fa",
    output:
        expand("seq/dm6.{{reference}}.{n}.ht2", n=range(1, 8)),
    wildcard_constraints:
        reference="full|small",
    log:
        "seq/dm6.{reference}.ht2.log",
    resources:
        mem_mb=32768,
        runtime=240,
    params:
        index="seq/dm6.{reference}",
    shell:
        "hisat2-build {input} {params.index} &> {log}"


# ----------------------------------------------------------------------------
# Bowtie2 index
rule bowtie2_index:
    input:
        "seq/dm6.{reference}.fa",
    output:
        expand("seq/dm6.{{reference}}.{n}.bt2", n=range(1, 2)),
    wildcard_constraints:
        reference="full|small",
    log:
        "seq/dm6.{reference}.bt2.log",
    resources:
        mem_mb=32768,
        runtime=240,
    params:
        index="seq/dm6.{reference}",
    shell:
        "bowtie2-build {input} {params.index} &> {log}"


# ----------------------------------------------------------------------------
# HISAT2 align.
#
# Note we're creating both SE and PE bams in serial rather than parallel
# (simplifies the snakefile)
rule hisat_align:
    input:
        index=lambda wc: expand(
            "seq/dm6.{reference}.{n}.ht2",
            reference="full" if wc.size == "full" else "small",
            n=range(1, 8),
        ),
        fastq_R1="rnaseq_samples/{sample}/{sample}.{size}_R1.fastq.gz",
        fastq_R2="rnaseq_samples/{sample}/{sample}.{size}_R2.fastq.gz",
    output:
        paired="rnaseq_samples/{sample}/{sample}.{size}.paired.sam",
        single="rnaseq_samples/{sample}/{sample}.{size}.single.sam",
    threads: 8
    resources:
        mem_mb=32768,
        runtime=lambda wc: 480 if wc.size == "full" else 60,
    params:
        index=lambda wc: "seq/dm6.full" if wc.size == "full" else "seq/dm6.small",
    run:
        shell(
            "hisat2 "
            "-x {params.index} "
            "-1 {input.fastq_R1} "
            "-2 {input.fastq_R2} "
            "-p {threads} "
            "-S {output.paired}"
        )
        shell(
            "hisat2 "
            "-x {params.index} "
            "-U {input.fastq_R1} "
            "-p {threads} "
            "-S {output.single}"
        )


# ------------------------------------------------------------------------------
# HISAT2 outputs SAM but most tools use BAM
rule rnaseq_bam:
    input:
        paired=rules.hisat_align.output.paired,
        single=rules.hisat_align.output.single,
    output:
        paired="rnaseq_samples/{sample}/{sample}.{size}.paired.bam",
        single="rnaseq_samples/{sample}/{sample}.{size}.single.bam",
    resources:
        mem_mb=4096,
        runtime=lambda wc: 240 if wc.size == "full" else 30,
    run:
        shell("samtools view -Sb {input.paired} > {output.paired}")
        shell("samtools view -Sb {input.single} > {output.single}")


rule rnaseq_sortbam:
    input:
        paired=rules.rnaseq_bam.output.paired,
        single=rules.rnaseq_bam.output.single,
    output:
        paired="rnaseq_samples/{sample}/{sample}.{size}.paired.sorted.bam",
        single="rnaseq_samples/{sample}/{sample}.{size}.single.sorted.bam",
    resources:
        mem_mb=8192,
        runtime=lambda wc: 240 if wc.size == "full" else 30,
        disk_mb=lambda wc: 51200 if wc.size == "full" else 2048,
    shell:
        'samtools sort -m 4G -T "$TMPDIR/paired" {input.paired} > {output.paired} '
        '&& samtools sort -m 4G -T "$TMPDIR/single" {input.single} > {output.single} '


# ----------------------------------------------------------------------------
# Bowtie2 align.
#
rule bowtie2_align:
    input:
        index=lambda wc: expand(
            "seq/dm6.{reference}.{n}.bt2",
            reference="full" if wc.size == "full" else "small",
            n=range(1, 2),
        ),
        fastq_R1="chipseq_samples/{sample}/{sample}.{size}_R1.fastq.gz",
        fastq_R2="chipseq_samples/{sample}/{sample}.{size}_R2.fastq.gz",
    output:
        paired="chipseq_samples/{sample}/{sample}.{size}.paired.sam",
        single="chipseq_samples/{sample}/{sample}.{size}.single.sam",
    threads: 8
    resources:
        mem_mb=32768,
        runtime=lambda wc: 240 if wc.size == "full" else 60,
    params:
        index=lambda wc: "seq/dm6.full" if wc.size == "full" else "seq/dm6.small",
    run:
        shell(
            "bowtie2 "
            "-x {params.index} "
            "-1 {input.fastq_R1} "
            "-2 {input.fastq_R2} "
            "-p {threads} "
            "-S {output.paired}"
        )
        shell(
            "bowtie2 "
            "-x {params.index} "
            "-U {input.fastq_R1} "
            "-p {threads} "
            "-S {output.single}"
        )


# ------------------------------------------------------------------------------
# Bowtie2 outputs SAM but most tools use BAM
rule chipseq_bam:
    input:
        paired=rules.bowtie2_align.output.paired,
        single=rules.bowtie2_align.output.single,
    output:
        paired="chipseq_samples/{sample}/{sample}.{size}.paired.bam",
        single="chipseq_samples/{sample}/{sample}.{size}.single.bam",
    resources:
        mem_mb=4096,
        runtime=lambda wc: 240 if wc.size == "full" else 30,
    run:
        shell("samtools view -Sb {input.paired} > {output.paired}")
        shell("samtools view -Sb {input.single} > {output.single}")


rule chipseq_sortbam:
    input:
        paired=rules.chipseq_bam.output.paired,
        single=rules.chipseq_bam.output.single,
    output:
        paired="chipseq_samples/{sample}/{sample}.{size}.paired.sorted.bam",
        single="chipseq_samples/{sample}/{sample}.{size}.single.sorted.bam",
    resources:
        mem_mb=8192,
        runtime=lambda wc: 240 if wc.size == "full" else 30,
        disk_mb=lambda wc: 51200 if wc.size == "full" else 2048,
    shell:
        'samtools sort -m 4G -T "$TMPDIR/paired" {input.paired} > {output.paired} '
        '&& samtools sort -m 4G -T "$TMPDIR/single" {input.single} > {output.single} '


# Previous iterations tried to subset the BAM by the limits and then convert to
# FASTQ. But since mates can span the limit boundaries, this can result in
# FASTQs with mismatched read counts.
#
# Still other iterations had tried to map to a restricted reference, but this
# still took a while, and any changes that would need to be made (e.g. in
# number of reads, or in the limits) would trigger a re-run from the beginning,
# including building the reference.
#
# Using seqtk here ensures that we're working at the read name level which,
# after all is what we care about for making a small FASTQ.
#
# Also note the parameters here for the maximum number of mapped and unmapped
# reads to include in the final small FASTQ.


rule rnaseq_small_fastq:
    input:
        bam="rnaseq_samples/{sample}/{sample}.full.paired.sorted.bam",
        full_fastq_R1=rules.download_rnaseq_fastqs.output.fastq_R1,
        full_fastq_R2=rules.download_rnaseq_fastqs.output.fastq_R2,
        limits=rules.limits.output,
    output:
        mapped_names="rnaseq_samples/{sample}/{sample}.{size}.names.mapped.lst",
        unmapped_names="rnaseq_samples/{sample}/{sample}.{size}.names.unmapped.lst",
        R1="rnaseq_samples/{sample}/{sample}.{size}_R1.fastq",
        R2="rnaseq_samples/{sample}/{sample}.{size}_R2.fastq",
    resources:
        mem_mb=8192,
        runtime=240,
        disk_mb=20480,
    run:
        mapped_n = rnaseq_mapped_n_config[wildcards.size]
        unmapped_n = rnaseq_unmapped_n_config[wildcards.size]

        # Names of mapped reads (either end) falling within region
        shell(
            "samtools view -h -L {input.limits} {input.bam} "
            " | samtools view -f 3 - "
            " | cut -f1 "
            ' | sort -S 2G -T "$TMPDIR" -u '
            " | head -n {mapped_n} > {output.mapped_names} "
        )

        # Names of unmapped reads
        shell(
            "samtools view -f 4 {input.bam} "
            " | cut -f1 "
            ' | sort -S 2G -T "$TMPDIR" -u '
            " | head -n {unmapped_n} > {output.unmapped_names} "
        )
        shell(
            "seqtk subseq {input.full_fastq_R1} {output.mapped_names} "
            "> {output.R1}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R1} {output.unmapped_names} "
            ">> {output.R1}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R2} {output.mapped_names} "
            "> {output.R2}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R2} {output.unmapped_names} "
            ">> {output.R2}"
        )


rule chipseq_small_fastq:
    # Select names from aligned reads then extract both FASTQ mates.
    # The mate outside LIMIT.bed can be a multimapper.
    input:
        bam="chipseq_samples/{sample}/{sample}.full.paired.sorted.bam",
        full_fastq_R1=rules.download_chipseq_fastqs.output.fastq_R1,
        full_fastq_R2=rules.download_chipseq_fastqs.output.fastq_R2,
        limits=rules.limits.output,
    output:
        uniquely_mapped_names="chipseq_samples/{sample}/{sample}.{size}.names.mapped.lst",
        multi_mapped_names="chipseq_samples/{sample}/{sample}.{size}.names.multi.lst",
        unmapped_names="chipseq_samples/{sample}/{sample}.{size}.names.unmapped.lst",
        R1="chipseq_samples/{sample}/{sample}.{size}_R1.fastq",
        R2="chipseq_samples/{sample}/{sample}.{size}_R2.fastq",
    resources:
        mem_mb=8192,
        runtime=240,
        disk_mb=51200,
    run:
        mapped_n = chipseq_mapped_n_config[wildcards.size]
        multi_n = chipseq_multimapped_n_config[wildcards.size]
        unmapped_n = chipseq_unmapped_n_config[wildcards.size]

        with tempfile.TemporaryDirectory(dir=resources.tmpdir) as work:
            unique = os.path.join(work, "unique")
            multi = os.path.join(work, "multi")
            unmapped = os.path.join(work, "unmapped")
            multi_only = os.path.join(work, "multi_only")
            unmapped_only = os.path.join(work, "unmapped_only")

            # Either end can qualify for these categories. We don't need to be
            # exact, we're just trying to get reasonable test data.
            #
            # Names of unique reads in region
            shell(
                "samtools view -L {input.limits} -F 12 "  # both ends mapped (exclude unmapped and mate-unmapped)
                "-e 'mapq > 20 && !exists([XS])' {input.bam} "  # XS tag would indicate alternative alignment
                "| cut -f1 "
                "| LC_ALL=C sort -S 1G -T {work} -u > {unique}"
            )

            # Names of multimappers
            shell(
                "samtools view -L {input.limits} -F 4 "  # consider individual ends
                "-e 'mapq < 20 && exists([XS])' {input.bam} "
                "| cut -f1 "
                "| LC_ALL=C sort -S 1G -T {work} -u > {multi}"
            )

            # Names of unmapped
            shell(
                "samtools view -f 12 {input.bam} "
                "| cut -f1 "
                "| LC_ALL=C sort -S 1G -T {work} -u > {unmapped}"
            )
            # Prevent duplicate pairs: unique wins over multi, then unmapped.
            shell("LC_ALL=C comm -23 {multi} {unique} > {multi_only}")
            shell(
                "LC_ALL=C comm -23 {unmapped} {unique} "
                "| LC_ALL=C comm -23 - {multi} > {unmapped_only}"
            )

            # Now restrict to our configured "quota" of read categories
            shell("head -n {mapped_n} {unique} > {output.uniquely_mapped_names}")
            shell("head -n {multi_n} {multi_only} > {output.multi_mapped_names}")
            shell("head -n {unmapped_n} {unmapped_only} > {output.unmapped_names}")

        shell(
            "seqtk subseq {input.full_fastq_R1} {output.uniquely_mapped_names} "
            "> {output.R1}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R1} {output.multi_mapped_names} "
            ">> {output.R1}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R1} {output.unmapped_names} "
            ">> {output.R1}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R2} {output.uniquely_mapped_names} "
            "> {output.R2}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R2} {output.multi_mapped_names} "
            ">> {output.R2}"
        )
        shell(
            "seqtk subseq {input.full_fastq_R2} {output.unmapped_names} "
            ">> {output.R2}"
        )


rule gzipped_fastq:
    input:
        "{assay}_samples/{sample}/{sample}.{size}_R{N}.fastq",
    output:
        "{assay}_samples/{sample}/{sample}.{size}_R{N}.fastq.gz",
    wildcard_constraints:
        size="small|tiny",
    resources:
        mem_mb=1024,
        runtime=30,
    shell:
        "gzip {input}"


rule gzipped_gtf:
    input:
        "{prefix}.gtf",
    output:
        "{prefix}.gtf.gz"
    resources:
        mem_mb=1024,
        runtime=30,
    shell:
        "gzip -c {input} > {output}"
