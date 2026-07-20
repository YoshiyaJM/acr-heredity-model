#!/usr/bin/env bash
set -euo pipefail
repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "$repo_dir/output"

"$repo_dir/bin/deterministic_model" \
  1 1e-5 0.001 0.0002 0.0005 0.01 1 1 0 0 0 0.1 1 1 0 \
  > "$repo_dir/output/deterministic_smoke.txt"

"$repo_dir/bin/stochastic_model" \
  1 100 0.1 3 0.01 1 1 0 0 \
  > "$repo_dir/output/stochastic_smoke.txt"

"$repo_dir/bin/WF_simulation" \
  1 100 0.1 3 10 0.01 1 0.1 0 0 \
  > "$repo_dir/output/WF_smoke.txt"

"$repo_dir/bin/moran_simulation" \
  1 100 0.1 0 0.1 10 0.01 1 0.1 0 0 \
  > "$repo_dir/output/moran_smoke.txt"

echo "Smoke tests completed. Outputs are in $repo_dir/output/"
