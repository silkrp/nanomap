# silkrp/nanomap: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Alignment](#alignment) - sorted, indexed BAM per sample
- [fastplong](#fastplong) - read trimming and filtering
- [Modification tag repair](#modification-tag-repair) - MM/ML/MN tags of trimmed reads
- [Host read removal](#host-read-removal) - xenograft samples (`--host_fasta`) only
- [Alignment QC](#alignment-qc) - cramino, sex check, mosdepth, modification tag check and modification call summary
- [Reference](#reference) - minimap2 index (only with `--save_reference`)
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Alignment

<details markdown="1">
<summary>Output files</summary>

- `alignment/`
  - `<sample>.bam`: reads aligned with minimap2 and sorted by coordinate.
  - `<sample>.bam.bai`: BAM index.
  - or, with `--output_format cram`: `<sample>.cram` and `<sample>.cram.crai`.

</details>

All input files of a sample are merged into one BAM with one read group (`ID` and `SM` = sample). minimap2 runs with `-x lr:hq` (`--minimap2_preset`), `-y` (copy the read tags kept by `--keep_tags`, by default MM, ML and MN, into the BAM), `-Y` (soft-clip supplementary alignments, so their modification tags still match the sequence) and `--MD`. The BAMs can go straight into `modkit pileup`.

With `--output_format cram` the alignments are published as CRAM instead (typically 40-60% smaller, with the same records and tags, including MM/ML/MN). Reading a CRAM needs the reference FASTA it was aligned to (e.g. `samtools view -T ref.fa`, `modkit pileup --ref ref.fa`), so keep that FASTA with the CRAMs.

### fastplong

<details markdown="1">
<summary>Output files</summary>

- `fastplong/`
  - `<sample>.fastplong.html`, `<sample>.fastplong.json`: read QC before and after trimming.
  - `<sample>.fastplong.log`: trimming and filtering summary.

</details>

[fastplong](https://github.com/OpenGene/fastplong) trims adapters and filters long reads. Its read-length, quality and filtering results are in the MultiQC report. Runs for `--mode dna` only; skipped with `--skip_fastplong`. The RNA modes align the reads untrimmed: Dorado already trims the adapters, fastplong's quality filter is tuned for DNA reads, and spliced alignment soft-clips leftover ends.

### Modification tag repair

<details markdown="1">
<summary>Output files</summary>

- `modtag_repair/`
  - `<sample>.repaired.log`: `modkit repair` log, listing each read it could not repair and why.
  - `<sample>.modtags_fixed.modtag_repair.tsv`: number of reads, reads repaired and reads whose MM/ML/MN tags were removed.

</details>

fastplong trims the read sequence but not its MM/ML/MN tags, which then no longer match the read: `modkit` fails or puts calls on the wrong bases. [`modkit repair`](https://github.com/nanoporetech/modkit) projects the tags of each untrimmed read onto its trimmed version. Reads it cannot repair (for example data without modified-base calls) are kept, with these tags removed. Skipped with `--skip_modtag_repair` or `--skip_fastplong`, in the RNA modes (no fastplong, so the tags still match), or when `--keep_tags` does not include MM.

### Host read removal

<details markdown="1">
<summary>Output files</summary>

- `qc/host_filter/`
  - `<sample>.host_filter.tsv`: mapped primary reads, host reads removed, host (%) and graft supplementary alignments on the host that were removed.

</details>

Only with `--host_fasta` (xenograft samples). Reads are aligned to the reference + host genome; reads whose primary alignment is on the host are removed from the BAM, as are graft reads' supplementary alignments to the host and the host contigs in the header (and host entries in SA tags). The published BAM therefore contains only reference contigs. The MultiQC table shows the host (%) per sample.

### Alignment QC

<details markdown="1">
<summary>Output files</summary>

- `qc/cramino/`
  - `<sample>.txt`: read count, yield, read N50 and length, identity and mean coverage, and (DNA) the normalised read count per chromosome used for the sex check.
- `qc/modtag_check/`
  - `<sample>.modtag_check.tsv`: number of primary and supplementary records checked (first 100,000 of each), how many have an MN tag, and how many have MN different from the sequence length (should be 0).
- `qc/modkit_summary/`
  - `<sample>.modkit_summary.tsv`: modkit summary of ~10,000 sampled reads (calls and fractions per modification).
- `qc/mosdepth/`
  - `<sample>.mosdepth.summary.txt`: coverage per contig and genome-wide.
  - `<sample>.mosdepth.global.dist.txt`: cumulative coverage distribution.

</details>

[cramino](https://github.com/wdecoster/cramino) summarises the reads and alignments of each BAM; the main numbers are in a MultiQC table. [mosdepth](https://github.com/brentp/mosdepth) (`-n --fast-mode`) measures coverage. **Sex check** (DNA only): from the cramino per-chromosome read counts (`--karyotype`), the read density of chrX and chrY is divided by that of the median autosome. A female sample (XX) gives about 1.0 for chrX and 0 for chrY; a male sample (XY) about 0.5 for chrX and 0.3-0.5 for chrY (much of chrY cannot be mapped uniquely). The MultiQC table shows both ratios and the inferred sex (XX, XY, X0 for one X and no Y, or unclear). Tumours and cell lines are often aneuploid or have lost chrY, so use it as a guide, for example to spot sample swaps against the expected sex. It needs a human reference with chr1-22 and chrX (with or without the `chr` prefix); otherwise it reports NA.

**Modification calls** ([modkit summary](https://github.com/nanoporetech/modkit), ~10,000 sampled reads): the percentage of passing calls for each modification (e.g. 5mC and 5hmC for DNA, m6A or pseU for direct RNA) and of unmodified bases. This is QC only, to catch a sample basecalled without a modification model (0 reads with calls, also reported as a warning in the log) or with a different model from the rest of a batch. Methylation itself is called downstream (e.g. `modkit pileup`). Skipped with `--skip_modkit_summary`, and for `--mode cdna`.

The modification tag check confirms that the MM/ML tags in the final BAM describe the stored sequences (MN equal to the sequence length); a mismatch is also reported as a warning in the Nextflow log. Skipped with `--skip_cramino` / `--skip_mosdepth` / `--skip_modtag_check`. For `--mode cdna` / `direct_rna`, cramino runs with `--spliced` and mosdepth is skipped; the tag check is skipped for cDNA.

### Reference

<details markdown="1">
<summary>Output files</summary>

- `reference/`
  - `<fasta>_<host>.combined.fa`: reference + host genome (host contigs renamed `host_*`), with `--host_fasta`. Named after the two FASTA files; iGenomes FASTAs (all called `genome.fa`) are named after their build instead, e.g. `GRCh38_GRCm39.combined.fa`.
  - `<gtf>.junctions.bed`: annotated junctions (BED12) made from `--gtf` for spliced alignment (RNA modes).
  - `<fasta>.mmi`: minimap2 index built with `--minimap2_preset`. Saved with `--save_reference`; pass it to later runs with `--minimap2_index`.

</details>

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from fastplong, modkit repair, cramino and mosdepth. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
