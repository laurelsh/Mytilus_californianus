#!/usr/bin/env bash
set -euo pipefail
bundle_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ "$#" -gt 1 ]]; then
  echo "Usage: bash reproduce_figures.sh [NEW_OUTPUT_DIRECTORY]" >&2
  exit 2
fi
if [[ "$#" -eq 1 ]]; then
  if [[ -e "$1" ]]; then
    echo "Choose a new output directory; the requested path already exists." >&2
    exit 2
  fi
  mkdir -p -- "$1"
  output_dir="$(cd -- "$1" && pwd)"
else
  mkdir -p -- "$bundle_dir/reproduction_exports"
  output_dir="$(mktemp -d "$bundle_dir/reproduction_exports/R_figures.XXXXXXXX")"
fi
echo "New figure export directory: $output_dir"
exec Rscript --vanilla "$bundle_dir/r_plotting/render_figures.R" \
  "$bundle_dir/r_plotting" "$bundle_dir" "$output_dir"
