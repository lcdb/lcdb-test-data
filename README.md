# LCDB test data

This repository stores small amounts of example data that can be used for
testing along with the code to reproduce the data.

## Downloading data
See the `data` directory in this repo to download some already-prepared data from *Drosophila melanogaster*.
Use the URL format `https://github.com/lcdb/lcdb-test-data/blob/master/$PATH?raw=true` to download.
For example, to download the file `rnaseq_samples/sample1/sample1.tiny_R1.fastq.gz`, use the following URL:

https://github.com/lcdb/lcdb-test-data/blob/master/data/rnaseq_samples/sample1/sample1.tiny_R1.fastq.gz?raw=true


## Building data sets

Create and activate the tool environment (with conda-forge and bioconda configured):

```bash
conda create -p ./env --file requirements.txt python=3
conda activate ./env
```

You may need to use a profile for your HPC system, in which case include `--profile` to thecommand below.


```bash
snakemake -n
sbatch WRAPPER_SLURM --profile $PROFILE
```

Final FASTQs, SAMs, BAMs, references, and indexes remain in the shared working
directory. Allow **hundreds of GB of shared storage** for the full build,
including about 29 GB of downloaded FASTQs and concurrent intermediate files.
Neither `disk_mb` nor lscratch reserves shared-filesystem capacity.

When complete, run the `cp-data-to-repo.sh` script to just copy over the small
example data to this repo, and then make the commits.

## Strategy

The workflow prepares RNA-seq and ChIP-seq examples from
[GSE205353](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205353)
(BioProject PRJNA844560), studying Ubx in L3 wing and haltere imaginal discs.
The full dm6 genome, annotation, and transcriptome use FlyBase r6.11
(FB2016_03), downloaded from the HTTPS FlyBase archive.

FASTQs are aligned to the full reference, then read names are selected using
`LIMIT.bed` (created by the `limits` rule). Both mates are retrieved from the
original FASTQs using the same name lists. The reference genome, transcriptome,
and annotation are subset to these BED intervals (zero-based, half-open):

| Chromosome | Start | End | Purpose |
|---|---:|---:|---|
| chr2L | 0 | 1,000,000 | Original test region |
| chr2R | 0 | 1,000,000 | Original test region |
| chr3R | 16,300,000 | 17,300,000 | BX-C, including Ubx, abd-A, and Abd-B |

The assay-specific `rnaseq_*_n_config` and `chipseq_*_n_config` dictionaries
control the maximum number of pairs per category; fewer are used if fewer
qualify. Defaults:

| Assay | Size | Mapped/unique pairs | Multi pairs | Unmapped pairs |
|---|---|---:|---:|---:|
| RNA-seq | small | 250,000 | — | 1,000 |
| RNA-seq | tiny | 10,000 | — | 100 |
| ChIP-seq | small | 150,000 | 15,000 | 1,000 |
| ChIP-seq | tiny | 10,000 | 500 | 100 |


The resulting small/tiny FASTQs are re-aligned to the full genome, producing
both `.paired.sorted.bam` and `.single.sorted.bam`; the single-end alignment
uses R1 only.

In some cases, you may find that tests do not not have enough reads. In this
case, reset the values in those dictionaries and then force-rerun the
`chipseq_small_fastq` and `rnaseq_small_fastq` rules:

```
snakemake -d /path/to/output --forcerun chipseq_small_fastq rnaseq_small_fastq
```

A slightly more extreme adjustment would be use change the coordinates in the
`limits` rule, and then force-run that rule.

```
snakemake -d /path/to/output --forcerun limits
```

## RNA-seq data

The six RNA-seq runs are paired-end **2×151 bp** and **reverse-stranded**
(NEBNext Ultra Directional library preparation).


| Label | SRA accession | Description |
|---|---|---|
| sample1 | SRR19520472 | Wing rep1 |
| sample2 | SRR19520471 | Wing rep2 |
| sample3 | SRR19520470 | Wing rep3 |
| sample4 | SRR19520475 | Haltere rep1 |
| sample5 | SRR19520474 | Haltere rep2 |
| sample6 | SRR19520473 | Haltere rep3 |


## ChIP-seq data

The six Ubx IP/input pairs are paired-end **2×101 bp**. Each sample produces
`_R1.fastq.gz` and `_R2.fastq.gz`, paired-end BAMs, and single-end BAMs aligned
from R1 only.


| IP label | IP accession | Input label | Input accession | Description |
|---|---|---|---|---|
| ip_1 | SRR19452849 | input_1 | SRR19452846 | Wing rep1 |
| ip_2 | SRR19452848 | input_2 | SRR19452845 | Wing rep2 |
| ip_3 | SRR19452847 | input_3 | SRR19452844 | Wing rep3 |
| ip_4 | SRR19452855 | input_4 | SRR19452852 | Haltere rep1 |
| ip_5 | SRR19452854 | input_5 | SRR19452851 | Haltere rep2 |
| ip_6 | SRR19452853 | input_6 | SRR19452850 | Haltere rep3 |


ChIP selection filters individual alignments from the full paired-end BAM:

- **Unique:** an alignment overlaps `LIMIT.bed`, has both mates mapped
  (`-F 12`), has MAPQ > 20, and has no `XS` tag.
- **Multi:** a mapped alignment overlaps `LIMIT.bed`, has MAPQ < 20 and an
  `XS` tag, and the name is not in the unique candidates.
- **Unmapped:** an alignment indicates both mates unmapped (`-f 12`), and the
  name is not in either mapped category.

Candidate names are deduplicated and sorted bytewise. Category overlaps are
removed before applying the per-size caps, with unique taking precedence over
multi, then unmapped.

Both mates are extracted from the original FASTQs with the same name lists
and category order using `seqtk subseq`. Only one end needs to overlap the
region.
