# Figures 4 and S3 in the original R style

Current assets are `Figure_4_corrected.pdf/png` and `Figure_S3_corrected.pdf/png`. PDFs are Cairo vector exports at 12.5 x 8.5 and 13 x 6 inches; PNGs are 180-dpi previews. Source: `../r_plotting/render_figures_4_s3.R`. Use the local R notebook or the root `reproduce_figures.sh` entry.

The renderer reads the fixed 20,236-locus final union, region summaries, full-class means and paired display tables. It does not fit DSS, adjust P values, classify trends, standardize values or draw new random samples. The scientific `trend` and `native_trend` columns and the documented three-label numerical-tie correction are retained.

The paired heatmaps use the same recorded 6,000 loci and order (443 Increasing, 551 Decreasing, 5,006 Flat/Irregular), with 32,524 finite and 3,476 missing cells. The paired raw and standardized trajectories use the same 400 gray lines per trend, while colored means use all finite values in each complete class (1,506 Increasing, 1,910 Decreasing, 16,820 Flat/Irregular). The `display_data/` tables are unchanged; their original selection procedure and current R use are documented separately in `dss_figure_render_and_selection_manifest.json`.

The original blue-white-red pheatmap palette is restored for standardized values and white-to-black for raw values. Pale gold identifies unavailable methylation due to zero retained coverage and is separately keyed. Every cell is retained as a vector rectangle, with no smoothing or interpolation. A page-sized display cannot resolve all 6,000 rows individually. The standardized scale remains -2.1 to +2.1; the raw scale remains 0 to 1 with concise tick labels.

Panel A keeps the all-retained 23,536,296-CpG background and the accepted selected-set proportions. The brackets and arrows annotate the archived selected-set results. The actual Fisher tests compare each selected set with its mutually exclusive remainder, as stated in the caption, rather than testing two overlapping sets. BH adjustment and enrichment/depletion directions are unchanged. Eligibility-background sensitivities remain separate. Panel D retains within-trend proportions summing to one.

`rendering_data/` contains the native numerical checks, exact display identifier copies, full-class means and enrichment annotations. The input source files and model statistics remain unchanged. Current captions are in the root `FINAL_PUBLICATION_FIGURE_CAPTIONS.txt`. Earlier Python rendering instructions and image-format descriptions are stored only under `history/interim_matplotlib/`.
