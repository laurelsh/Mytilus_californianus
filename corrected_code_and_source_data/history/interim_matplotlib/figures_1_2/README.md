# Corrected publication Figures 1 and 2

The six primary image files are `Figure1_corrected.pdf`, `.svg`, `.png` and `Figure2_corrected.pdf`, `.svg`, `.png`. The PDFs and SVGs preserve vector text, axes, curves, uncertainty bands and violin outlines. Only the dense gene-point marks in Figure 2B are rasterized in vector exports. PNGs are 600 dpi. Both figures are 7.2 inches (182.88 mm) wide, close to the proof's 180 mm display width. Ordinary labels are at least 7.2 pt at the supplied physical size; the mathematical subscript in log10 is smaller by design. Fonts are embedded in the PDFs.

`figure_captions.txt` contains complete replacement captions. The `rendered/` directory contains smaller Poppler renders of the final PDFs for review, not the publication-resolution PNGs.

## Scientific definitions retained in these figures

Figure 1 uses the corrected MC09 profiles and the author's selected summed-transcript-TPM gene categories: 15,047 Low, 7,221 Intermediate and 3,884 High. Each complete curve has 140 separate bins. The display keeps a gene body five times the width of either flank, matching the proof's equal display width per bin. Figure 1B preserves the proof's four 100 bp upstream bins and the first 1% of the scaled gene body. Its points use global bins 17 through 21, rather than the entire first-3% zoom export. Upstream base-pair distances and the scaled body percentage have distinct labels; gray shading marks the scaled-body portion.

Figure 2 uses native MC24 state labels throughout: 586 high-promoter/high-body genes, 82 high-promoter/low-body genes, 8,038 low-promoter/high-body genes and 11,743 low-promoter/low-body genes. The native strict threshold labels are copied directly, not reconstructed from rounded methylation values. The five exact-boundary cases remain unclassified.

Figure 2B uses all 20,449 classified genes. Gaussian violin estimates and white mean circles use the complete log10(TPM+1) values. In the final data, 42 values exceed the old plotting limit of 3.5, comprising 2 high-promoter/high-body, 29 low-promoter/high-body and 11 low-promoter/low-body genes. The largest transformed value is 4.732676099435903. All these genes are included in the revised points, means and density estimates. Jitter is deterministic with seed 20261211. The Gaussian bandwidth follows R's `bw.nrd0` rule; each violin is normalized to the same maximum width and evaluated over the observed range plus three bandwidths at either end.

Figure 2C uses freshly calculated MC24 profiles for the same MC24 state groups. It preserves the proof's equal display widths for the upstream, body and downstream regions, while retaining all 140 distinct bin centers. The body is scaled, not assigned a fixed physical length. Figure 1 and Figure 2 retain the proof's respective color schemes.

Faint bands in the profile panels show mean ± 1 SEM from finite gene observations within each group and bin. Each gene contributes at most one value per distinct bin. Group membership totals are not the per-bin finite denominators. These bands describe variation across genes within the selected specimen.

## Sources and checks

`source_data/` contains byte-identical copies of the returned final summaries and the previously verified regional gene table. `source_manifest.json` records their original relative paths, sizes and SHA256 hashes. The plotting program verifies the source checksums and checks native group membership, every profile bin, group counts, finite-value partitions, all SEM values, the exact Figure 1B subset and the complete Figure 2B gene population. All 46 plotting checks passed. The separate independent profile audit passed 109 checks over 3,101 summary and zoom rows before plotting.

`figure_data/` provides the exact plotted profile summaries, all Figure 2B genes and jitter positions, and counts and expression statistics. `figure_validation.json` records the checks, runtime versions, scientific display choices and output hashes. `export_quality.json` records image dimensions and PDF text-boundary checks. The final PDFs were rendered with Poppler and visually inspected after correcting the legend placement. No text extends outside either PDF canvas.

This bundle plots existing, checked numerical reports. It does not contain the large BSseq objects or the MC24 gene-by-bin RDS, and does not independently repeat their native-R computation.

## Rebuild

With the Python package versions in `requirements.txt` installed, run:

```bash
python3 plot_figures_1_2.py
```

The script finds the accompanying source files relative to its own location and rebuilds both figures, captions, exact plotted tables and validation report. It does not modify the source TSVs. The saved Poppler review renders can be refreshed with:

```bash
pdftoppm -png -r 160 -singlefile Figure1_corrected.pdf rendered/Figure1_corrected
pdftoppm -png -r 160 -singlefile Figure2_corrected.pdf rendered/Figure2_corrected
```

The underlying source notebooks and previously supplied figure files remain unchanged.
