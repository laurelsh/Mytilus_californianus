# Corrected Figure S1 captions and display methods

## Primary Figure S1 caption

**Figure S1. Associations between CpG observed/expected and DNA methylation in coding sequences and 1-kb promoters.** (A) Coding sequences (CDS; 21,639 genes). (B) Promoters (18,606 genes). One transcript per gene was selected by the longest full annotated CDS before applying methylation filters; its own promoter was defined as up to 1,000 bp immediately upstream of its annotated transcription start site, excluding the start-site base. Known incomplete 5′ transcript boundaries were excluded from the promoter analysis. CDS sequences comprise the joined, strand-oriented annotated coding segments. Regional methylation was calculated from the corrected seven-specimen dataset as 100 times the unweighted mean of eligible CpG-specimen methylated-read/coverage ratios, with coverage of at least four reads per observation. Observed zero ratios contributed to these means. Each panel separately includes features with finite CpG o/e and a positive regional mean methylation percentage. The vertical axis is log10(mean methylation percentage + 10⁻⁶). Spearman correlations between CpG o/e and the plotted methylation values were −0.748 for CDS and −0.399 for promoters. Gray points show all included features; colored contours show two-dimensional Gaussian kernel density estimates. All included observations contribute to the correlations and density estimates, and both panels show their full observed ranges.

## All-transcript sensitivity caption

**Figure S1 sensitivity analysis using all eligible annotated transcripts.** (A) CDS: 42,967 transcript records representing 21,705 genes; Spearman ρ = −0.706. (B) Promoters: 35,965 transcript records representing 19,223 genes; Spearman ρ = −0.519. Definitions, coverage requirements, mean-methylation calculation, final inclusion criteria, transformation and density display follow the primary Figure S1. All eligible transcripts were retained before applying the panel-specific inclusion criteria. Multiple transcripts from one gene, including transcripts with identical feature sequences, can contribute records. The correlations describe sensitivity to transcript representation; transcript records are not independent biological replicates. The negative association is retained in both regions, while its magnitude changes with transcript representation. This sensitivity figure has a wider CpG o/e axis than the primary figure to show all observations.

## Display methods

- The figure reproduction code reads the four independently verified compact TSV files. It parses exported decimal values using pandas `float_precision="round_trip"` and plots the archived native-R log column directly. This preserves the original finite-precision ties used for the reported Spearman correlations.
- Every included row is plotted. There is no CpG o/e cutoff, subsampling, outlier removal, deduplication or new scientific selection step.
- Two-dimensional Gaussian KDE is computed using `scipy.stats.gaussian_kde(..., bw_method="scott")` from all plotted rows. The bandwidth factor is n^(−1/6) for two dimensions, with each panel's empirical covariance. Each estimated density has unit integral over the plane. Gaussian kernels can extend beyond physical data boundaries; observed points remain within the verified ranges.
- A single set of density levels and a common viridis color scale are used across all four panels. Full numerical grid dimensions, bandwidths, density levels, counts, axis limits and source SHA256 hashes are written to `figure_s1_render_validation.json`.
- Primary axes: CpG o/e −0.055 to 2.75; sensitivity axes: −0.082 to 4.1. Both figures: transformed methylation −2.4 to 2.25. Negative x-axis padding keeps observed CpG o/e = 0 points from being clipped; no negative observations are present.
- Outputs include PDF and SVG with vector text, contours and point markers, plus 600-dpi PNG. A smaller preview PNG is for screen review.
- No P values are reported or interpreted. The all-transcript analysis remains descriptive because records within genes are dependent.

## Reproduction

The compact `data/` directory, `make_figure_s1.py` and `Figure_S1_reproduction.ipynb` are sufficient to reproduce these figure exports. Run `python make_figure_s1.py`, or open the notebook in a Python environment with NumPy, pandas, SciPy, Matplotlib and IPython available. The notebook does not install packages or rerun the cluster methylation reconstruction. It uses the completed, independently checked native-R exports and writes only a separate `notebook_exports/` directory.

## Interpretation and boundary note

The primary and all-transcript populations are not identical to the historical proof tables. Changes incorporate the agreed transcript selection, both-strand sequence parsing, feature definitions, coordinate corrections and common source/mask. A changed coefficient cannot be attributed solely to a one-base coordinate shift.

One primary CDS has CpG o/e = 0 and a positive mean methylation value. This record is retained according to the specified definitions: its canonical genomic CpG C positions lie inside the CDS while their partner G bases lie outside; its joined CDS sequence contains no CG dinucleotide. Region assignment uses the canonical genomic C position, whereas CpG o/e uses sequence dinucleotides. This observation is audited, not a missing value or a plotting error.
