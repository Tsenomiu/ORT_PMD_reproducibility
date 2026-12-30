#!/bin/sh
set -eu

CODE_DIR=$(CDPATH= cd -- "$(dirname -- "$0")/figures" && pwd)
RELEASE_ROOT=$(CDPATH= cd -- "$CODE_DIR/.." && pwd)
BUILD_DIR=${1:?Usage: sh render.sh NEW_OUTPUT_DIR}
if [ -e "$BUILD_DIR" ]; then echo "Choose a new output directory." >&2; exit 1; fi
mkdir -p "$BUILD_DIR"
BUILD_DIR=$(cd "$BUILD_DIR" && pwd)
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PYTHON=${PYTHON:-python3}
SHARED="$CODE_DIR/_shared/ancibd_v62"
SUMMARY="$RELEASE_ROOT/data/summary"
MPLCONFIGDIR=${MPLCONFIGDIR:-"$BUILD_DIR/.mplconfig"}
export MPLCONFIGDIR

mkdir -p "$BUILD_DIR" "$MPLCONFIGDIR"
"$PYTHON" -c 'import matplotlib, numpy, PIL'

check_pdf() {
  label=$1
  path=$2
  test -s "$path"
  if command -v pdfinfo >/dev/null 2>&1; then
    pages=$(pdfinfo "$path" | awk '/^Pages:/ {print $2}')
    test "$pages" = 1
  fi
  printf 'PASS: %s -> %s\n' "$label" "$path"
}

"$PYTHON" "$CODE_DIR/figure_04_ibd_summary/make_figures.py" \
  --asymmetric "$SUMMARY/ancibd/asymmetric_fulludg_raw.tsv" \
  --summary "$SUMMARY/ancibd/cross_treatment_pair_summary.tsv" \
  --resource-manifest "$SHARED/resource_manifest_minimal.json" \
  --output-dir "$BUILD_DIR"
check_pdf 'Figure 4' "$BUILD_DIR/figure_04_ibd_summary.pdf"
check_pdf 'Supplementary Figure S8' "$BUILD_DIR/supplementary_08_ibd_length_count.pdf"

"$PYTHON" "$CODE_DIR/figure_05_ibd_karyogram/make_figure.py" \
  --base "$SHARED" \
  --resource-manifest "$SHARED/resource_manifest_minimal.json" \
  --output-dir "$BUILD_DIR"
check_pdf 'Figure 5' "$BUILD_DIR/figure_05_ibd_karyogram.pdf"

ORT_FIGURE_OUTPUT="$BUILD_DIR/figure_07_pca.pdf" \
  "$PYTHON" "$CODE_DIR/figure_07_pca/make_figure.py"
check_pdf 'Figure 7 (aggregate reference background)' "$BUILD_DIR/figure_07_pca.pdf"

"$PYTHON" "$CODE_DIR/supplementary_07_ibd_matrix/make_figure.py" \
  --summary "$SUMMARY/ancibd/cross_treatment_pair_summary.tsv" \
  --resource-manifest "$SHARED/resource_manifest_minimal.json" \
  --output "$BUILD_DIR/supplementary_07_ibd_matrix.pdf"
check_pdf 'Supplementary Figure S7' "$BUILD_DIR/supplementary_07_ibd_matrix.pdf"
