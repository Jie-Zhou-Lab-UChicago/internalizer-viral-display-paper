#!/usr/bin/env bash
# run_all.sh -- run the whole CDR-H3 residue clustering pipeline.
#
# Equivalent to `make all && make check`, but needs nothing beyond R and Python,
# so it also works on a machine without make (e.g. macOS without the Xcode
# Command Line Tools).
#
#   ./run_all.sh            # full pipeline + verification
#   ./run_all.sh --clean    # remove generated files first
#
# Env overrides: PY=python3.11 R=/usr/local/bin/Rscript ./run_all.sh

set -euo pipefail

cd "$(dirname "$0")"

PY="${PY:-python3}"
R="${R:-Rscript}"

if [[ "${1:-}" == "--clean" ]]; then
  echo "== cleaning generated files"
  rm -f data/derived/*.csv data/derived/*.txt
  rm -f results/SourceData_CDR3_residue_heatmap.xlsx
  rm -f results/figures/heatmap_average.png results/figures/heatmap_average.pdf
  rm -f prism/*.csv
  shift || true
fi

command -v "$PY" >/dev/null || { echo "error: '$PY' not found (set PY=...)" >&2; exit 1; }
command -v "$R"  >/dev/null || { echo "error: '$R' not found (set R=...)" >&2; exit 1; }

"$R" -e 'if (!requireNamespace("pheatmap", quietly=TRUE)) {
           cat("error: R package pheatmap is not installed\n");
           cat("  install.packages(\"pheatmap\")\n"); quit(status=1) }' >/dev/null

echo "== 1/5  rebuild and verify combined.csv"
"$PY" scripts/01_build_combined.py

echo
echo "== 2/5  clustering and figure (pheatmap)"
"$R" scripts/02_heatmap_pheatmap.R

echo
echo "== 3/5  Source Data workbook and Prism tables"
"$PY" scripts/03_source_data.py

echo
echo "== 4/5  verify the workbook against the raw per-length files"
"$PY" scripts/regions.py
echo
"$PY" scripts/verify_source_data.py

echo
echo "== 5/5  confirm the figure still matches the original script"
"$R" scripts/04_compare_to_original.R

echo
echo "== done"
echo "   results/SourceData_CDR3_residue_heatmap.xlsx"
echo "   results/figures/heatmap_average.png"
echo "   results/figures/heatmap_average.pdf"
echo "   prism/*.csv"
