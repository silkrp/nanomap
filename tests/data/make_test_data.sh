#!/usr/bin/env bash
# Rebuild the test dataset. Run from tests/data/. Needs python3 and docker.
set -euo pipefail
python3 make_test_data.py
docker run --rm --platform linux/amd64 -v "$PWD":/d -w /d community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4 \
    samtools import -T '*' -o sample2_run1.bam sample2_run1.fastq.gz
rm sample2_run1.fastq.gz

# Prebuilt minimap2 indexes (lr:hq, as the pipeline builds them for --mode dna) for the
# --minimap2_index tests: the reference alone, and reference + host as COMBINE_REFERENCE makes it
# (host contigs renamed host_*).
{ cat reference.fa; sed 's/^>/>host_/' host.fa; } > reference_host.combined.fa
docker run --rm --platform linux/amd64 -v "$PWD":/d -w /d community.wave.seqera.io/library/minimap2:2.30--dde6b0c5fbc82ebd \
    sh -c 'minimap2 -x lr:hq -d reference.mmi reference.fa && minimap2 -x lr:hq -d reference_host.combined.mmi reference_host.combined.fa'
rm reference_host.combined.fa
