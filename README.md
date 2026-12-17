# 3SEQtools

Pipelines for processing and QC of data from Smart-3SEQ or classic 3SEQ. Most scripts will show their usage options if you invoke them with the `--help` flag. Most scripts have hardcoded constants defined at the top so you can customize them to your needs.


## Read alignment

### `star_smart-3seq.sh` (the main pipeline script)

Starts from a list of single-end Illumina FASTQ files and aligns them into sorted, indexed BAM files using STAR with optional gene hit counts using featureCounts. `cutadapt`, `STAR`, `samtools`, and `featureCounts` are expected to be in your `PATH`. You must provide the path to a prepared STAR genome directory. `pypy` is preferred for performance but not required. Note that STAR uses a lot of memory, e.g. about 30 GB for the human genome, so be sure to run this on a suitable computer. Parallel instances of STAR share the same genome in memory, so this heavy usage doesn't scale, but each instance may still use 1 GB of RAM or more for its input data.

#### Options

* `-f [GTF/GFF3 file]`: Use featureCounts to create gene hit tables, one per input file. These can be read into R with `read.featureCounts()` from the [bioinfo repo](https://github.com/jwfoley/bioinfo)
* `-n`: Do not create BAM files (you might not need them if you create gene hit tables)

### `quasi-align_smart-3seq.sh`, `novoalign_smart-3seq.sh`

Old experimental pipelines using other (quasi-)aligners. These didn't seem to work well and haven't been tested in years.

### `slurm_*.sh`

Old wrappers to run the pipeline on SLURM Workload Manager. These scripts haven't been maintained in years.


## FASTQ alteration (helper scripts)

### `extract_umi.py`

Moves the UMI to the read metadata and discards the G-overhang in every read of FASTQ data. Generates a simple log of trimmed read lengths. `star_smart-seq.sh` invokes this, and then Cutadapt do the poly(A) and adapter removal. Much faster with PyPy.

### `trim_fastq.sh`

Bulk wrapper for `extract_umi.py` to perform the UMI extraction and adapter/poly(A) trimming and output trimmed FASTQ files. This is only useful if trimmed FASTQ needs to be stored for later examination; `star_smart-3seq.sh` already performs these steps on the fly.


## Read-counting

### `make_expression_table.R`

Makes a table of gene expression, including read counts, TPM, and optionally DESeq2 rlog, from a list of BAM files. rlog may take a long time with large numbers of samples so this can be disabled with `--no-rlog`.


## Quality-control scripts

### `categorize_alignments.py`

Categorizes alignments by their positions relative to annotated genes.

### `qc_3seq.R`

Makes graphs and tables from the output (log files) of `align_smart-3seq.sh` or equivalent.

### `graph_trimmed_lengths.R`

Makes graphs of trimmed insert lengths from the log files of `extract_umi.py`.

### `aggregate_star_logs.py`

Collects the log files from STAR alignments into a simple spreadsheet.

### `trim_fastqc.sh`

Wrapper to run FastQC after trimming the data with `extract_umi.py`.


## Reference genome filtering

### `find_reference_homopolymers.py`

Uses a very (too?) simple algorithm to find sites in the reference sequence that might attract off-target priming with the oligo(dT) anchor.

### `blacklist_alignments.py`

Marks or removes reads from a BAM file that are inside unwanted regions in a BED file. Not sure if this is useful.
