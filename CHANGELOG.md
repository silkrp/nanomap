# silkrp/nanomap: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Rebuild of the earlier nanomap pipeline (now `nanomap_old`) on the nf-core template 4.2.2.

### `Added`

- Samplesheet `sample,reads`: one row per FASTQ.gz or unaligned (Dorado) BAM; rows with the same sample are merged.
- `PREPARE_READS`: merges a sample's inputs into one FASTQ.gz and keeps only the read-header tags in `--keep_tags` (default `MM,ML,MN`).
- fastplong read trimming / filtering (`--skip_fastplong` to turn it off).
- minimap2 alignment with `-x lr:hq` (`--minimap2_preset`) for both the index and the alignment, `-y` to copy tags, `-Y` (soft-clipped supplementaries) and `--MD`.
- Repair of the modification tags of trimmed reads: fastplong trims SEQ but not MM/ML/MN. The trimmed and untrimmed reads are name-sorted unaligned BAMs, `modkit repair` projects the tags onto the trimmed reads, and reads it cannot repair are kept with MM/ML/MN removed (counts in `modtag_repair/<sample>.modtags_fixed.modtag_repair.tsv`). `--skip_modtag_repair` turns it off; it is also skipped with `--skip_fastplong` or when `--keep_tags` does not include MM.
- `--minimap2_index` to use a prebuilt index; `--save_reference` to save the one the pipeline builds.
- Alignment QC: cramino (reads, yield, N50, identity, coverage; MultiQC table) and mosdepth (`-n --fast-mode`); `--skip_cramino`, `--skip_mosdepth`.
- MultiQC: fastplong, modification tag repair, cramino and mosdepth sections, in pipeline order.
- Documentation (README, usage, output, citations).
- `--mode dna|cdna|direct_rna`: spliced alignment for RNA (`-x splice:hq`, or `-x splice -uf -k14` for direct RNA) with annotated junctions from `--gtf` (`paftools.js gff2bed`) or `--junc_bed` (minimap2/align module patched with a junction BED input); cramino `--spliced`; mosdepth skipped for RNA; tag repair skipped for cDNA.
- Sex check (DNA): cramino `--karyotype` per-chromosome read counts -> chrX and chrY density relative to the median autosome and an inferred sex (XX / XY / X0 / unclear) in MultiQC.
- `--host_fasta`: host read removal for xenograft (PDX) samples. Reads are aligned to the reference + host genome (host contigs `host_*`); HOST_FILTER removes reads whose primary alignment is on the host, graft supplementary alignments on the host, host SA entries and host contigs; % host per sample in MultiQC. `test_pdx` profile.
- Checks that a prebuilt `--minimap2_index` matches `--host_fasta`, before any alignment (CHECK_INDEX reads the index's sequence names with `minimap2 -a index.mmi` on no reads; MINIMAP2_ALIGN waits for it): the run stops if a reference-only index is used with `--host_fasta`, or a combined reference + host index without it. HOST_FILTER also stops if its BAM has no host contigs.
- `--min_read_length` (fastplong `--length_required`).
- Modification call summary (local MODKIT_SUMMARY, modkit summary on ~10,000 reads): % of each modification per sample in MultiQC, with a warning for samples without calls; `--skip_modkit_summary`.
- `--output_format cram`: publish CRAM (samtools view, reference-based compression) instead of BAM; QC runs on the BAM before conversion.
- `--secondary=no` by default (`--keep_secondary` to keep secondary alignments).
- Modification tag check on the final BAMs (MN equal to sequence length; MultiQC table and log warning); `--skip_modtag_check`.
- `test_rna` profile (3 spliced test genes, GTF and cDNA reads).
- Small local test dataset (`tests/data/`, made by `make_test_data.sh`).

### `Fixed`

- Direct RNA settings (`-uf -k14`) are only used with `--mode direct_rna` (the old pipeline applied them whenever `--direct_rna` was set, which nf-schema 2.3.0 read as true even for `--direct_rna false`).
- Only one RG tag per read: Dorado's RG tag is no longer copied alongside the one minimap2 adds.
- RNA modes no longer run fastplong (and so no tag repair): Dorado already trims the adapters, fastplong's quality filter is tuned for DNA reads and can drop many good direct RNA reads, and spliced alignment soft-clips leftover ends. This also avoids a `modkit repair` segmentation fault seen on a direct RNA PDX sample.
- RNA modes: the junction BED for spliced alignment is no longer made with `paftools.js gff2bed`, which failed on position-sorted GTFs such as the iGenomes NCBI GRCh38 `genes.gtf` ("inconsistent thick start or end for transcript NM_198317.2"). Exons are now grouped by transcript wherever they are in the file.
- MM/ML/MN tags of reads trimmed by fastplong no longer describe the untrimmed read (modkit panics / wrong calls with the old pipeline).
- Supplementary alignments are soft-clipped (`-Y`), so their MM/ML tags still match SEQ.

### `Dependencies`

- Nextflow >= 26.04.0, nf-schema 2.8.0, minimap2 2.30, fastplong 0.4.1, samtools 1.25, modkit 0.6.4, cramino 2.0.0, mosdepth 0.3.14.

### `Deprecated`

- FastQC (slow on long reads; fastplong reports the same read QC) and NanoPlot / samtools stats (overlap with cramino).
