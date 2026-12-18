# silkrp/nanomap: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

silkrp/nanomap aligns Oxford Nanopore DNA reads basecalled by Dorado, keeping their base-modification calls (MM/ML/MN tags), and produces one coordinate-sorted, indexed BAM per sample.

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 2 columns, and a header row as shown in the example below.

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
sample,reads
SAMPLE1,/data/SAMPLE1.fastq.gz
SAMPLE2,/data/SAMPLE2_flowcell1.bam
SAMPLE2,/data/SAMPLE2_flowcell2.bam
SAMPLE3,/data/SAMPLE3_run1.fastq.gz
SAMPLE3,/data/SAMPLE3_run2.bam
```

| Column   | Description                                                                                                                                     |
| -------- | ----------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample` | Sample name, used for the output files and the read group. Rows with the same name (e.g. several flow cells) are merged into one BAM. No spaces. |
| `reads`  | Full path to a gzipped FASTQ (`.fastq.gz` / `.fq.gz`) or an unaligned BAM (`.bam`) from Dorado. FASTQ and BAM can be mixed within a sample.     |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

### Modification tags

Dorado writes the modification calls into each read as MM, ML and MN tags (in the BAM, or in the FASTQ header with `--emit-fastq`). Only the tags in `--keep_tags` (default `MM,ML,MN`) are kept and copied into the aligned BAM; Dorado's other tags are dropped, which avoids a second RG tag and the large move table (mv).

For DNA, after fastplong trimming, the tags are repaired with `modkit repair` so that they match the trimmed reads (see [output](output.md#modification-tag-repair)). Data without modification calls still runs; use `--skip_modtag_repair` to skip the repair step for it.

### Reference and index

Give the reference with `--fasta` (or `--genome` with iGenomes). The minimap2 index is built with the same preset as the alignment (`--minimap2_preset`, default `lr:hq`). To save time on later runs, save it with `--save_reference` and pass it back with `--minimap2_index`. A prebuilt index must have been made with the same preset (`minimap2 -x lr:hq -d ref.mmi ref.fa`).

### Xenograft (PDX) samples: host read removal

For patient-derived xenografts, give the host genome with `--host_fasta` (e.g. mouse GRCm39). Reads are then aligned to the reference and the host genome together (host contigs renamed `host_*`), so host reads map to the host instead of to conserved regions of the reference, where they would look like copy-number gains, variants or breakpoints. Reads whose primary alignment is on the host are removed, together with the host contigs, so the final BAM looks like an alignment to the reference alone. The share of host reads per sample is reported in MultiQC (`qc/host_filter/`).

The combined index is larger (e.g. human + mouse is about twice the size of human alone) and is built in every run unless you save it with `--save_reference` (`reference/<fasta>_<host>.combined.mmi`, e.g. `GRCh38_GRCm39.combined.mmi` with iGenomes FASTAs) and pass it back with `--minimap2_index`, keeping `--host_fasta` to switch on the host filtering. The pipeline checks a prebuilt index before any sample is aligned (it reads the index's sequence names, which takes a minute or two for a whole genome) and stops with an error if it does not match `--host_fasta`: a reference-only index with `--host_fasta` (nothing would be filtered), or a combined index without `--host_fasta` (host reads would be kept).

### RNA (`--mode`)

`--mode` sets how the reads are aligned:

| `--mode`        | Reads                       | minimap2                         | QC                                     |
| --------------- | --------------------------- | -------------------------------- | -------------------------------------- |
| `dna` (default) | genomic DNA                 | `-x lr:hq`                       | cramino, mosdepth, tag check           |
| `cdna`          | cDNA (either strand)        | `-x splice:hq`                   | cramino `--spliced`                    |
| `direct_rna`    | direct RNA (sense strand)   | `-x splice -uf -k14`             | cramino `--spliced`, tag check         |

The RNA modes use annotated splice junctions (minimap2 `--junc-bed`) from `--gtf` (or the GTF of `--genome`), or from a BED12 given with `--junc_bed`. mosdepth is skipped (genome coverage is not meaningful for RNA). cDNA has no modification calls, so the tag repair and check are skipped for `--mode cdna`; direct RNA keeps its modification tags (e.g. m6A) like DNA.

To find out which kind of reads you have, look at the basecalling model in a read's RG tag (`zcat reads.fastq.gz | head -1`): `rna004_...` models are direct RNA; cDNA is basecalled with a DNA model (`dna_r10.4.1_...`).

The minimap2 index depends on the mode (`--minimap2_preset`, and `-k14` for direct RNA), so a prebuilt `--minimap2_index` must have been built for the same mode.

### Read length filter

`--min_read_length` discards reads shorter than this many bases during fastplong filtering (fastplong's default is 20 bp). fastplong only runs for `--mode dna`, so it has no effect in the RNA modes. Very short ONT reads map less uniquely and rarely span structural variants; 500-1000 bp is a common cut-off for whole-genome data.

### BAM or CRAM output

`--output_format cram` publishes CRAM instead of BAM: typically 40-60% smaller, with all tags kept (MM/ML/MN included). Tools need the reference FASTA used for the alignment to read a CRAM (`samtools ... -T ref.fa`, `modkit pileup --ref ref.fa`, or the `REF_PATH` environment variable), so keep that FASTA with the CRAMs. The QC steps run on the BAM before conversion.

### Secondary alignments

minimap2 runs with `--secondary=no`: secondary alignments have no sequence but keep the MM/ML tags, and are not used for variant, copy-number or methylation calling. Use `--keep_secondary` to keep them.

## Running on Eddie

`run_nanomap.sh` (next to the pipeline checkout) runs the pipeline on Eddie with `eddie.config` (SGE, Singularity, resources for whole-genome samples):

```bash
./run_nanomap.sh samplesheet.csv
./run_nanomap.sh samplesheet_rna.csv --mode direct_rna
```

It uses `--genome GRCh38` from the Eddie iGenomes copy (`--igenomes_base` must be given on the command line: it does not change the `--genome` paths when set in a `-c` config file), publishes outputs as hard links (`--publish_dir_mode link`) so the BAMs are not stored twice, and always resumes. A sample needs several times its read size in `work/` while it runs; delete `work/` after a successful run.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run silkrp/nanomap --input ./samplesheet.csv --outdir ./results --fasta GRCh38.fa -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run silkrp/nanomap -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull silkrp/nanomap
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [silkrp/nanomap releases page](https://github.com/silkrp/nanomap/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`, `test_rna`, `test_pdx`
  - Complete configurations for testing DNA, RNA (cDNA) and xenograft (host read removal) runs on the small dataset in `tests/data/`
  - Need no other parameters, but must be run from a clone of the repository (the test samplesheets use relative paths): `nextflow run . -profile test,docker --outdir results_test`
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
