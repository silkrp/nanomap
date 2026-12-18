# silkrp/nanomap

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/silkrp/nanomap)
[![GitHub Actions CI Status](https://github.com/silkrp/nanomap/actions/workflows/nf-test.yml/badge.svg)](https://github.com/silkrp/nanomap/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/silkrp/nanomap/actions/workflows/linting.yml/badge.svg)](https://github.com/silkrp/nanomap/actions/workflows/linting.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

**silkrp/nanomap** aligns Oxford Nanopore whole-genome DNA, cDNA and direct RNA reads to a reference genome, and keeps the base-modification (methylation) calls made by Dorado. It takes Dorado FASTQ.gz files or unaligned BAMs, and gives one sorted, indexed BAM (or CRAM) per sample and a MultiQC report.

It does alignment and QC only. Methylation calling (`modkit pileup`), variant, structural-variant and copy-number calling are left to downstream tools, and the BAMs are made to go straight into them.

What it takes care of:

- **Several input files per sample** (flow cells, runs; FASTQ and BAM mixed) are merged into one BAM with one read group.
- **Modification calls survive trimming.** Read trimming shortens the sequence but not Dorado's MM/ML/MN tags, so the calls no longer match the read: `modkit` then fails, or puts calls on the wrong bases. nanomap repairs the tags of the trimmed reads with `modkit repair`, and checks the final BAMs.
- **DNA, cDNA and direct RNA** (`--mode`), with spliced alignment and annotated junctions for RNA.
- **Xenograft (PDX) samples:** mouse (host) reads can be removed by aligning to the human and mouse genomes together (`--host_fasta`).
- **QC for every sample:** read length and quality, yield, N50, identity, coverage, a sex check, a summary of the modification calls and the share of host reads, in one MultiQC report.

## Pipeline overview

```mermaid
flowchart TD
    A["Dorado FASTQ.gz / unaligned BAM<br/>(one or more per sample)"] --> B["PREPARE_READS<br/>merge per sample, keep MM/ML/MN tags"]
    B --> C["fastplong (DNA)<br/>trim + filter reads"]
    C --> D["modkit repair<br/>fit MM/ML/MN to the trimmed reads"]
    D --> E["minimap2<br/>align (dna / cdna / direct_rna)"]
    R["--fasta / --genome<br/>(+ --host_fasta)"] --> I["minimap2 index<br/>(or --minimap2_index)"]
    G["--gtf / --junc_bed<br/>(RNA modes)"] --> E
    I --> E
    E --> H{"--host_fasta?"}
    H -- yes --> HF["HOST_FILTER<br/>remove host reads + contigs"]
    H -- no --> O
    HF --> O["sorted, indexed BAM"]
    O -- "--output_format cram" --> CR["CRAM"]
    O --> Q["QC: cramino + sex check, mosdepth,<br/>modification tag check, modkit summary"]
    Q --> M["MultiQC report"]
```

1. **Prepare reads** ([`samtools`](https://www.htslib.org/)): merge each sample's input files into one, keeping only the read tags in `--keep_tags` (default `MM,ML,MN`).
2. **Trim and filter** ([`fastplong`](https://github.com/OpenGene/fastplong), DNA only): quality and adapter trimming, read filtering (`--min_read_length`). The RNA modes skip it: Dorado already trims the adapters, and fastplong's quality filter is tuned for DNA reads.
3. **Repair the modification tags** ([`modkit repair`](https://github.com/nanoporetech/modkit), DNA only, after fastplong): copy each read's MM/ML/MN from the untrimmed read onto the trimmed read. Reads that cannot be repaired are kept, without the tags.
4. **Align** ([`minimap2`](https://github.com/lh3/minimap2)): with `-y` (copy the tags into the BAM), `-Y` (soft-clip supplementary alignments so their tags still match) and `--secondary=no`; spliced alignment with annotated junctions for RNA.
5. **Remove host reads** (`--host_fasta` only): drop reads whose best alignment is on the host genome.
6. **Alignment QC** ([`cramino`](https://github.com/wdecoster/cramino) with a sex check, [`mosdepth`](https://github.com/brentp/mosdepth), modification tag check, [`modkit summary`](https://github.com/nanoporetech/modkit)).
7. **Report** ([`MultiQC`](http://multiqc.info/)).

## Modes

| `--mode`        | Reads                     | minimap2                        | Junctions                    | QC                                                    |
| --------------- | ------------------------- | ------------------------------- | ---------------------------- | ----------------------------------------------------- |
| `dna` (default) | whole-genome DNA          | `-x lr:hq`                      | -                            | cramino + sex check, mosdepth, tag check, modkit summary |
| `cdna`          | cDNA (either strand)      | `-x splice:hq`                  | `--gtf` or `--junc_bed`      | cramino `--spliced`                                   |
| `direct_rna`    | direct RNA (sense strand) | `-x splice -uf -k14`            | `--gtf` or `--junc_bed`      | cramino `--spliced`, tag check, modkit summary        |

Neither RNA mode runs fastplong, so the reads are aligned untrimmed and no tag repair is needed. cDNA has no modification calls, so the modification QC is skipped for `--mode cdna`. Direct RNA keeps its modification tags (e.g. m6A), like DNA. Not sure which you have? The basecalling model in a read's RG tag tells you: `rna004_...` is direct RNA; cDNA is basecalled with a DNA model (`dna_r10.4.1_...`).

## Quick start

You need [Nextflow](https://www.nextflow.io/docs/latest/getstarted.html#installation) ≥ 26.04 and Docker, Singularity/Apptainer or Conda.

**1. Samplesheet**: one row per input file; rows with the same `sample` are merged.

```csv title="samplesheet.csv"
sample,reads
SAMPLE1,/data/SAMPLE1.fastq.gz
SAMPLE2,/data/SAMPLE2_flowcell1.bam
SAMPLE2,/data/SAMPLE2_flowcell2.bam
```

`reads` is a gzipped FASTQ (`.fastq.gz` / `.fq.gz`) or an unaligned BAM from Dorado. For the modification calls to be kept, the FASTQ must carry the MM/ML tags in its read headers (Dorado `--emit-fastq` with a modification model), or use Dorado's BAM.

**2. Run**

```bash
# whole-genome DNA
nextflow run silkrp/nanomap -r dev -profile singularity \
    --input samplesheet.csv --fasta GRCh38.fa --outdir results

# direct RNA, with gene annotation for the splice junctions
nextflow run silkrp/nanomap -r dev -profile singularity \
    --input samplesheet_rna.csv --fasta GRCh38.fa --gtf genes.gtf \
    --mode direct_rna --outdir results_rna

# xenograft (PDX): remove mouse reads, CRAM output
nextflow run silkrp/nanomap -r dev -profile singularity \
    --input samplesheet_pdx.csv --fasta GRCh38.fa --host_fasta GRCm39.fa \
    --output_format cram --outdir results_pdx
```

`--genome GRCh38` (iGenomes) can replace `--fasta` (and `--gtf`). Until the first release, use `-r dev`.

**3. Reuse the index.** Building the minimap2 index takes a while for a whole genome. Save it once with `--save_reference`, then pass it to later runs:

```bash
nextflow run silkrp/nanomap ... --minimap2_index results/reference/GRCh38.mmi
```

The index depends on the minimap2 preset, so it has to come from a run with the same `--mode` (or be built with the same preset, e.g. `minimap2 -x lr:hq -d GRCh38.mmi GRCh38.fa`). For PDX runs, save and reuse the combined index (`reference/<fasta>_<host>.combined.mmi`) and keep `--host_fasta`.

> [!WARNING]
> Give pipeline parameters on the command line or with `-params-file`. Config files given with `-c` can set anything else (resources, executor, containers), but not parameters; see the [nf-core docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Main parameters

| Parameter                    | Default            | Description                                                                                                   |
| ---------------------------- | ------------------ | ------------------------------------------------------------------------------------------------------------- |
| `--input`                    |                    | Samplesheet (`sample,reads`).                                                                                 |
| `--outdir`                   |                    | Output directory.                                                                                             |
| `--mode`                     | `dna`              | `dna`, `cdna` or `direct_rna`.                                                                                |
| `--fasta` / `--genome`       |                    | Reference FASTA, or an iGenomes name.                                                                         |
| `--gtf` / `--junc_bed`       |                    | Gene annotation, or a BED12 of junctions, for the RNA modes.                                                  |
| `--host_fasta`               |                    | Host genome (e.g. mouse) for xenograft samples: host reads are removed.                                       |
| `--minimap2_index`           |                    | Prebuilt minimap2 index (`.mmi`), to skip building it.                                                        |
| `--save_reference`           | `false`            | Save the index (and the junction BED / combined reference) to `reference/`.                                   |
| `--output_format`            | `bam`              | `bam` or `cram`. A CRAM needs the reference FASTA to be read.                                                  |
| `--keep_tags`                | `MM,ML,MN`         | Read tags to keep from the input (`*` for all). Dorado's other tags (e.g. RG, the move table) are dropped.      |
| `--min_read_length`          | fastplong's (20 bp) | Discard reads shorter than this (DNA only).                                                                  |
| `--minimap2_preset`          | by mode            | minimap2 `-x` preset, for both the index and the alignment.                                                   |
| `--keep_secondary`           | `false`            | Keep secondary alignments (off by default: they have no sequence, but keep the MM/ML tags).                   |
| `--skip_fastplong`           | `false`            | Align DNA reads untrimmed (tag repair is then not needed and skipped). The RNA modes always skip fastplong.   |
| `--skip_modtag_repair`       | `false`            | Skip the tag repair (e.g. data without modification calls).                                                  |
| `--skip_cramino`, `--skip_mosdepth`, `--skip_modtag_check`, `--skip_modkit_summary` | `false` | Skip a QC step.                                                  |

Run `nextflow run silkrp/nanomap --help` for all parameters, and see [usage](docs/usage.md) for the details of each feature.

## Built-in checks

The pipeline stops, or warns, instead of producing BAMs that look fine but are not:

- **Modification tags:** after alignment, the first 100,000 primary and supplementary records of each BAM are checked for MN equal to the sequence length. Any mismatch is a warning in the log and in MultiQC.
- **Samples without modification calls:** reported as a warning (0 reads with calls), e.g. a sample basecalled without a modification model.
- **Host index:** a prebuilt `--minimap2_index` is checked before any sample is aligned. With `--host_fasta`, the run stops if it is a reference-only index (nothing would be filtered); without `--host_fasta`, it stops if the index contains host contigs (host reads would be kept).
- **Inputs and parameters** are validated against the [schema](nextflow_schema.json) before anything runs (file types, modes, presets).

## Output

```
results/
├── alignment/            <sample>.bam + .bai   (or .cram + .crai with --output_format cram)
├── fastplong/            read QC and trimming reports (DNA)
├── modtag_repair/        modkit repair log and counts of repaired reads (DNA)
├── qc/
│   ├── cramino/          reads, yield, N50, identity, coverage, per-chromosome counts
│   ├── mosdepth/         coverage (DNA)
│   ├── modtag_check/     MN tag check (should be 0 mismatches)
│   ├── modkit_summary/   % of each modification (e.g. 5mC, 5hmC)
│   └── host_filter/      % host reads (--host_fasta)
├── reference/            minimap2 index, junction BED, combined reference (--save_reference)
├── multiqc/              multiqc_report.html
└── pipeline_info/        run reports, software versions
```

What to look at in the MultiQC report:

| Section                   | Look for                                                                                                     |
| ------------------------- | ------------------------------------------------------------------------------------------------------------ |
| fastplong                 | read length and quality, and how many reads were filtered out.                                               |
| Modification tag repair   | reads repaired; reads whose tags were removed (should be few, unless the data has no modification calls).    |
| Host filter (PDX)         | % host reads per sample.                                                                                     |
| cramino                   | yield, read N50, identity (~99% for recent R10.4.1 sup data), mean coverage.                                 |
| Sex check (DNA)           | inferred sex against the expected one, to spot sample swaps; tumours and cell lines can be aneuploid or lose chrY. |
| mosdepth (DNA)            | coverage distribution and per chromosome.                                                                    |
| Modification tag check    | 0 mismatches.                                                                                                |
| Modification calls        | similar % 5mC across a batch; 0 reads with calls means the sample has no modification calls.                 |

See [output](docs/output.md) for every file.

## Testing

Small test datasets are included in `tests/data/` (100 kb test genome). From a clone of the repository:

```bash
nextflow run . -profile test,docker     --outdir results_test       # DNA, two samples (one from two files)
nextflow run . -profile test_rna,docker --outdir results_test_rna   # cDNA (add --mode direct_rna for direct RNA)
nextflow run . -profile test_pdx,docker --outdir results_test_pdx   # xenograft, host read removal

nf-test test --profile +docker                                      # all tests, compared with the snapshots
```

## Credits

silkrp/nanomap was written by Ryan Silk.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
