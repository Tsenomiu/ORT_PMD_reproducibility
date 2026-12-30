#!/bin/sh
# Regenerate both formats without copying prior or submitted images.
set -eu
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=0
out=${1:-../}
mkdir -p "$out"
rsvg-convert -f pdf -o "$out/Figure_1.pdf" Figure_1.svg
rsvg-convert -w 4500 -h 2700 -f png -o "$out/Figure_1.png" Figure_1.svg
exiftool -overwrite_original -PNG:PixelsPerUnitX=23622 -PNG:PixelsPerUnitY=23622 -PNG:PixelUnits=meters "$out/Figure_1.png"
