# silkrp/nanomap

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/silkrp/nanomap)
[![GitHub Actions CI Status](https://github.com/silkrp/nanomap/actions/workflows/nf-test.yml/badge.svg)](https://github.com/silkrp/nanomap/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/silkrp/nanomap/actions/workflows/linting.yml/badge.svg)](https://github.com/silkrp/nanomap/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/silkrp/nanomap)

## Introduction

**silkrp/nanomap** aligns Oxford Nanopore DNA reads (or cDNA / direct RNA reads with `--mode`) to a reference genome and keeps their base-modification (methylation) calls. It takes Dorado FASTQ.gz files or unaligned BAMs (several per sample are merged), trims them with fastplong, repairs the MM/ML/MN modification tags of the trimmed reads with modkit, aligns with minimap2 and produces sorted, indexed BAMs ready for `modkit pileup`, together with a MultiQC report.

1. Merge each sample's input files and keep only the wanted read tags (`samtools`)
2. Read trimming and filtering ([`fastplong`](https://github.com/OpenGene/fastplong))
3. Repair the modification tags of trimmed reads ([`modkit repair`](https://github.com/nanoporetech/modkit))
4. Alignment ([`minimap2`](https://github.com/lh3/minimap2): `-x lr:hq -y -Y` for DNA; spliced alignment with annotated junctions for RNA)
5. Optional: host (e.g. mouse) read removal for xenograft samples (`--host_fasta`)
6. Alignment QC ([`cramino`](https://github.com/wdecoster/cramino) incl. a sex check, [`mosdepth`](https://github.com/brentp/mosdepth), modification tag check and call summary)
7. QC report ([`MultiQC`](http://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet with one row per input file:

`samplesheet.csv`:

```csv
sample,reads
SAMPLE1,/path/to/SAMPLE1.fastq.gz
SAMPLE2,/path/to/SAMPLE2_run1.bam
SAMPLE2,/path/to/SAMPLE2_run2.bam
```

`reads` is a FASTQ.gz or an unaligned BAM from Dorado. Rows with the same `sample` are merged into one BAM.

Now, you can run the pipeline using:

```bash
nextflow run silkrp/nanomap \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta GRCh38.fa \
   --outdir <OUTDIR>
```

Add `--minimap2_index GRCh38.lr_hq.mmi` to reuse an index built with `minimap2 -x lr:hq -d` (or saved by an earlier run with `--save_reference`).

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Credits

silkrp/nanomap was originally written by Ryan Silk.

We thank the following people for their extensive assistance in the development of this pipeline:


## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use silkrp/nanomap for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
