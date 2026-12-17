#!/usr/bin/env bash
# One command: data, build, tests, experiments, tables, and plots.
# Final paper/proposal PDFs are maintained as deliverables; do not overwrite them here.
# About 70 minutes of benchmarking on one core; keep the machine otherwise idle.
set -euo pipefail
cd "$(dirname "$0")"
./scripts/get_data.sh
make -j2 all build/bench-cg
make check
python3 scripts/run.py all
python3 scripts/analyze.py
