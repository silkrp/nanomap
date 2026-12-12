# silkrp/nanomap: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Rebuild of nanomap (v1, now `nanomap_old`) on the nf-core template 4.2.2.

### `Added`

- Samplesheet `sample,reads`: one row per FASTQ.gz or unaligned (Dorado) BAM; rows with the same sample are merged.
- `PREPARE_READS`: merges a sample's inputs into one FASTQ.gz and keeps only the read-header tags in `--keep_tags` (default `MM,ML,MN`).
- fastplong read trimming / filtering (`--skip_fastplong` to turn it off).
- minimap2 alignment with `-x lr:hq` (`--minimap2_preset`) for both the index and the alignment, `-y` to copy tags, `-Y` (soft-clipped supplementaries) and `--MD`.
- `--minimap2_index` to use a prebuilt index; `--save_reference` to save the one the pipeline builds.
- Small local test dataset (`tests/data/`, made by `make_test_data.sh`).

### `Fixed`

- Only one RG tag per read: Dorado's RG tag is no longer copied alongside the one minimap2 adds.
- Supplementary alignments are soft-clipped (`-Y`), so their MM/ML tags still match SEQ.

### `Dependencies`

- Nextflow >= 26.04.0, nf-schema 2.8.0, minimap2 2.30, fastplong 0.4.1, samtools 1.25.

### `Deprecated`
