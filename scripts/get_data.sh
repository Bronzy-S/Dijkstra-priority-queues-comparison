#!/usr/bin/env bash
# Fetch road networks and the DIMACS reference solver from pinned commits of
# public GitHub mirrors, verify SHA-256, and build data/graphs/*.gr.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
TMP=$(mktemp -d)
mkdir -p "$ROOT/data/raw" "$ROOT/third_party"

fetch() {  # repo commit path...
  local repo=$1 commit=$2; shift 2
  local d="$TMP/${repo//\//_}"
  git clone -q --filter=blob:none --no-checkout "https://github.com/$repo" "$d"
  git -C "$d" checkout -q "$commit" -- "$@"
}

fetch lbwang95/RSP 759fe271012e2407220da9c8811e1e141ca278ff \
  data/NY/USA-road-{d,t}.NY.gr data/BAY/USA-road-{d,t}.BAY.gr data/COL/USA-road-{d,t}.COL.gr
cp "$TMP"/lbwang95_RSP/data/*/USA-road-*.gr "$ROOT/data/raw/"

fetch gpalma/gdbb 061d37dad3f9a7238e4401cb5f7255c25c9f879f graphs/files/USA-road-d.{FLA,NY}.gr.sif.bz2
cp "$TMP"/gpalma_gdbb/graphs/files/*.sif.bz2 "$ROOT/data/raw/"

fetch agent42-wp/shortest-path-pt 7c1b6d814eb17bf798cf217e100e831dc92f1a34 data/USA-road-t.{NW,NY}.gr.gz
cp "$TMP"/agent42-wp_shortest-path-pt/data/USA-road-t.{NW,NY}.gr.gz "$ROOT/data/raw/"

fetch ben-strasser/road-graphs-pace16 d65496ca1e6a99e3fb782af04ef706b7f39ce876 {NE,CAL,LKS,E}.gr.xz
cp "$TMP"/ben-strasser_road-graphs-pace16/{NE,CAL,LKS,E}.gr.xz "$ROOT/data/raw/"

fetch lintang-b-s/skripsi_code 772f234596e76422aa11610f7e40ba7cee6809ba dimacs-ch9-1.1
rm -rf "$ROOT/third_party/dimacs-ch9"
cp -r "$TMP"/lintang-b-s_skripsi_code/dimacs-ch9-1.1 "$ROOT/third_party/dimacs-ch9"

rm -rf "$TMP"
(cd "$ROOT/data/raw" && sha256sum -c ../SHA256SUMS)
python3 "$ROOT/scripts/prepare.py"
