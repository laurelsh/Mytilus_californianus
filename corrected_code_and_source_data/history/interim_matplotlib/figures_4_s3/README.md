# Corrected Figure 4 and Figure S3

`Figure_4_corrected.pdf` contains the four-panel main figure. `Figure_S3_corrected.pdf` contains the matched raw heatmap and the promised raw age-class trajectories. SVG, 600-dpi PNG and smaller preview PNG versions are supplied for both.

`make_dss_figures.py` reproduces both figures from completed, independently audited DSS exports. `Figures_4_S3_reproduction.ipynb` runs that figure-only workflow in Jupyter. It does not install dependencies, rerun DSS or modify analysis inputs.

The authoritative plotting file is `data/DML_union_fdr05_final_plot_data.tsv.gz`. Its `trend` column is the reviewed publication class and `native_trend` preserves the initial native assignment. Exactly three roundoff-only native Decreasing assignments become Flat/Irregular under the documented 1e-12 numerical-tie rule. All other original numeric fields are preserved. The final totals are 1,506 Increasing, 1,910 Decreasing and 16,820 Flat/Irregular, across the unchanged union of 20,236 loci.

The other native union and native trend-summary files in `data/` are retained as provenance. Do not substitute their native 1,913/16,817 grouping for the reviewed final grouping. The two explicitly named `_final` audit summary tables provide the final expected all-locus means and regional proportions. Plotting recomputes those summaries from the reviewed union and verifies agreement before rendering.

`display_data/` contains exact random selections, source values and final plotted summaries. `dss_figure_render_and_selection_manifest.json` records source hashes, sampling algorithm, matched raw/standardized selections, finite counts and axes. `Figures_4_S3_captions_and_display_methods.md` gives the complete captions and interpretation notes.

The sampler is NumPy MT19937 seeded with 1. All 6,000 heatmap IDs are shared by the standardized and raw heatmaps. All 400 per-trend trajectory IDs are shared by standardized and raw trajectory panels. Colored means use every finite locus in each full trend class. No uncertainty bands across loci are displayed.

Dependencies used: NumPy 2.3.5, pandas 2.2.3 and Matplotlib 3.10.8. The notebook additionally uses IPython. No automatic package installation is included. Its code cells were syntax-checked; the standalone script was executed successfully to generate the supplied assets. The notebook itself was not executed.
