#!/usr/bin/env bash
# Rebuild the test dataset. Run from tests/data/. Needs python3 and docker.
set -euo pipefail
python3 make_test_data.py
docker run --rm --platform linux/amd64 -v "$PWD":/d -w /d community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4 \
    samtools import -T '*' -o sample2_run1.bam sample2_run1.fastq.gz
rm sample2_run1.fastq.gz
