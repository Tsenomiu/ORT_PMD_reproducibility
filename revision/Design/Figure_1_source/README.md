# Figure 1. Study workflow

`Figure_1.svg` contains editable text, boxes and connectors. Both preparation branches now distinguish the 3 h pre-library USER treatment (full-UDG only) from the 15 min USER incubation after ligation (both library types). The timing and temperature follow the manuscript's library preparation protocol. The rounded coverage values are from Qualimap, not the mean autosomal depths used for downsampling. The 24–26% interval denotes the two rounded terminal 3′ G→A frequencies, not a confidence interval. The dashed arrow leads directly from deduplicated alignments to mitochondrial and genetic sex analyses.

## Export

Run `sh render.sh ./exports` in this directory. The destination is relative to this directory unless an absolute path is given. The script writes a 190.5 × 114.3 mm vector PDF and a 4500 × 2700 pixel PNG at 600 dpi (23,622 pixels per metre). No network connection or read-level data are needed.

Requirements: POSIX shell, librsvg (`rsvg-convert` 2.60.0), ExifTool (13.25), Arial regular and bold or a compatible sans serif. The source uses Arial with Liberation Sans as a fallback. Different fonts or renderer versions can affect text widths. The script fixes the PDF date for reproducibility.

## Verification

Check that each preparation branch contains “After ligation: USER opens the loop adaptor (15 min at 37°C)” and only the full-UDG branch lists 3 h at 37°C. Verify the four Qualimap depths against the Figure 1 legend. With Poppler, `pdftotext -layout exports/Figure_1.pdf -` shows the labels and `pdfimages -list exports/Figure_1.pdf` should list no raster images. Inspect both exports for line clipping and font substitutions.
