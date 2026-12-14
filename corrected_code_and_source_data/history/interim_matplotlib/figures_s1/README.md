# Completed Figure S1 reproduction package

The primary figure is `Figure_S1_corrected.pdf`; the corresponding SVG and 600-dpi PNG provide alternative formats. The separate `Figure_S1_all_transcripts_sensitivity` files show the agreed all-transcript comparison and should not replace the primary panel.

`data/` contains the four independently checked, compact plotting tables and a correlation summary. `make_figure_s1.py` regenerates both figures. `Figure_S1_reproduction.ipynb` provides the same workflow in Jupyter. It is explicitly a figure-reproduction notebook, using completed native-R exports; it does not rerun the full cluster analysis.

See `Figure_S1_captions_and_display_methods.md` for captions and full display conventions. `figure_s1_render_validation.json` records source hashes, exact rho verification, row and gene counts, axes and KDE parameters. The plotting program asserts every point lies strictly inside its panel axes.

Dependencies used for these exports: Python, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and Matplotlib 3.10.8. The notebook additionally uses IPython. No automatic package installation is included. Notebook code cells passed Python syntax checks; the standalone plotting code was executed to produce the supplied figure assets.

The provided data preserve the native-R log values. Recomputing those logs with a different math library can perturb sub-ULP ties and alter an unrounded Spearman coefficient by less than one millionth. The published three-decimal coefficients are unchanged, and the archived values are used here.
