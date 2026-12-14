# Figure S1 and the all-transcript sensitivity figure in the original R style

Current assets are `Figure_S1_corrected.pdf/png` and `Figure_S4_all_transcripts_sensitivity.pdf/png`. The all-transcript sensitivity figure keeps its working label, S4, in its file names; it is not part of the article. Both PDFs are 10 x 5 inch vector Cairo exports; PNGs are 180-dpi previews. Source: `../r_plotting/render_figures_s1_s4.R`. Use `Figure_S1_reproduction.ipynb` in an R kernel or the root shell entry.

The four source tables in `data/` and their native Spearman summary remain byte-identical. The renderer reads the archived native-R `log10_mean_percent_plus_1e_minus_6` column directly and does not recompute the displayed correlations. Primary counts remain 21,639 CDS genes and 18,606 promoter genes; sensitivity counts remain 42,967 CDS transcripts and 35,965 promoter transcripts. All observations, including zero CpG o/e, contribute to the figure and density display.

The final density display restores the original R method: `ggplot2::stat_density_2d(contour=FALSE, n=200)`, based on `MASS::kde2d` with marginal normal-reference bandwidths. Each panel's exact 200 x 200 grid is saved in `rendering_data/`, with effective kernel scales and the actual contour levels. Filled contours use alpha 0.40 and line contours use linewidth 0.9. The panels share a continuous viridis density color scale; the ten-bin contour levels can differ by panel. This display deliberately differs from the interim SciPy Scott full-covariance density. No scientific population, transformed value or reported correlation changed.

All observed points fit within the retained full axes. The corrected y-axis uses methylation percentage plus 1e-6, rather than a mislabeled proportion. S4 transcript records within genes remain dependent and are not independent biological replicates. No P values are inferred by the plotting code.

Read `rendering_data/S1_S4_density_method.txt` and `S1_S4_density_parameters.tsv` for the native display details and `S1_S4_numerical_QA.tsv` for the completed checks. The captions supplied with the proof corrections are in the root `FINAL_PUBLICATION_FIGURE_CAPTIONS.txt` (the article's legends are the final versions); historical caption/display documents are under `history/interim_matplotlib/`.

## Interpretation and boundary note

The primary and all-transcript populations are not identical to the historical proof tables. Changes incorporate the agreed transcript selection, both-strand sequence parsing, feature definitions, coordinate corrections and common source/mask. A changed coefficient cannot be attributed solely to a one-base coordinate shift.

One primary CDS has CpG o/e = 0 and a positive mean methylation value. This record is retained according to the specified definitions: its canonical genomic CpG C positions lie inside the CDS while their partner G bases lie outside; its joined CDS sequence contains no CG dinucleotide. Region assignment uses the canonical genomic C position, whereas CpG o/e uses sequence dinucleotides. This observation is audited, not a missing value or a plotting error.
