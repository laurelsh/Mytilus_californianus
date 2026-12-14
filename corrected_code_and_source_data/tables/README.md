# Corrected supplementary tables

The Table S2, S3 and S5 CSV files are byte-identical copies of the verified publication replacements. The Table S4 files were added on 14 Dec 2026.

- Table S2 gives native per-specimen partial Spearman sensitivity results.
- Table S3 gives native regional-threshold sensitivity results.
- Table S5 gives all seven corrected per-specimen global methylation means and their equally weighted arithmetic mean, 9.63616883682262% (9.6% rounded). MC11 remains in this seven-specimen global summary.
- Table S4 gives the corrected WGS mean coverage of the seven specimens, the `total` row (genome-wide mean depth) of each mosdepth summary, next to the earlier values, which were read from the first scaffold's row (log `01`, line 72, `NR==2`). The seven summaries are in `TableS4_mosdepth_summaries/`. The corrected command is:

  ```bash
  for f in wgs_coverage_bt2/*.mosdepth.summary.txt; do
    s=$(basename "$f" .mosdepth.summary.txt)
    awk -v s="$s" '$1=="total" {print s "\t" $4}' "$f"
  done
  ```

Preserve the supplied native numerical strings. Decimal re-ranking of the per-gene exports cannot recover every native floating-point distinction among ties. A numeric P value of zero records underflow; use the supplied display field `<1e-300`, not `P=0`, in the publication. The corrected global summary is an equal-specimen mean, not a pooled read fraction or pooled CpG-by-specimen ratio.

Native source tables and model reports are in `../scientific_results/global/` and `../scientific_results/regional/`. The code used for those completed calculations is in `../scientific_scripts/global_regional/`. All figure reconstructions included in this supplement have completed; final figure choices are documented in the root README.
