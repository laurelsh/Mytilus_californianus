# Figures 1 and 2 in the original R style

Current assets are `Figure1_corrected.pdf/png` and `Figure2_corrected.pdf/png`. PDFs are vector Cairo exports at the original 13 x 5 and 16 x 5 inch sizes; PNGs are 180-dpi previews. The R source is `../r_plotting/render_figures_1_2.R`. Use the R notebook in this folder or the root `reproduce_figures.sh` entry.

Figure 1 retains MC09 methylation, summed-transcript TPM categories (15,047 Low, 7,221 Intermediate, 3,884 High), all 140 profile bins and the 400-bp/first-1%-body zoom. Figure 2 retains MC24 for states and profiles, strict boundary exclusions, four state counts (586, 82, 8,038, 11,743), and all 20,449 classified genes. Its complete high-expression tail is included.

Native mean/SEM profile tables and finite-observation denominators are read directly. Figure 2B uses the complete archived expression values and fixed jitter positions. Its current violin display is ggplot2's native Gaussian `stat_ydensity` with `bw="nrd0"`, `adjust=1`, `trim=FALSE`, `scale="width"`, and identity positioning for the single violin per state. White circles retain the arithmetic mean of the transformed values. The native R summary checks are in `rendering_data/`.

`source_data/` and `figure_data/` retain all original corrected numerical exports byte-for-byte. The existing expression-statistics input includes fields from the interim Python density grid; the current R code uses its archived counts and means, not those old grid bounds. The source manifest records historical input origins; it does not identify a current Python renderer.

Current captions are in the root `FINAL_PUBLICATION_FIGURE_CAPTIONS.txt`. The former Python renderer, validation records, 600-dpi/SVG descriptions and old local captions are retained only in the explicitly historical directory.
