# Corrected supplementary tables

The three CSV files are byte-identical copies of the verified publication replacements.

- Table S2 gives native per-specimen partial Spearman sensitivity results.
- Table S3 gives native regional-threshold sensitivity results.
- Table S5 gives all seven corrected per-specimen global methylation means and their equally weighted arithmetic mean, 9.63616883682262% (9.6% rounded). MC11 remains in this seven-specimen global summary.

Preserve the supplied native numerical strings. Decimal re-ranking of the per-gene exports cannot recover every native floating-point distinction among ties. A numeric P value of zero records underflow; use the supplied display field `<1e-300`, not `P=0`, in the publication. The corrected global summary is an equal-specimen mean, not a pooled read fraction or pooled CpG-by-specimen ratio.

Native source tables and model reports are in `../scientific_results/global/` and `../scientific_results/regional/`. The code used for those completed calculations is in `../scientific_scripts/global_regional/`. All figure reconstructions included in this supplement have completed; final figure choices are documented in the root README.
