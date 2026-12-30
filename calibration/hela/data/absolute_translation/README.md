# Absolute transcript-scale transfer

[Battich, Stoeger and Pelkmans, 2013](https://doi.org/10.1038/nmeth.2657)
measured bDNA-smFISH spots in HeLa Kyoto. The two biological replicates
are in [Supplementary Table 3](https://static-content.springer.com/esm/art%3A10.1038%2Fnmeth.2657/MediaObjects/41592_2013_BFnmeth2657_MOESM348_ESM.xlsx).
The source SHA-256 is
`2b6380e02ad9445cde9a712bedc764de3712916e9b39c5ce33f296229fe2d2bf`.
The source is independent of the Nagaraj RNA-seq assay used to allocate
the model's transcript stocks. Differences in cell lineage, culture,
RNA selection and annotation remain possible.

Cells were grown in DMEM with 10% FCS and glutamine. Imaging covered
the cell height with z-stacks. Cell outlines and nuclei were segmented.
The spot measurements predominantly reflect cytoplasmic transcripts.
The image classification excluded mitotic, multinucleate and poorly
segmented cells. These population means therefore do not describe
all phases equally or include all nuclear RNA with known efficiency.
The table reports mean spots per cell, corrected spots per cell and
fractions above background for each biological replicate. It does
not provide a per-gene standard error or the full single-cell distribution.
Probe efficiency, isoforms, spot overlap and background can affect
absolute counts. The two replicate means give a limited indication of
between-preparation variability.

## Frozen comparison

The model's Nagaraj gene fractions are multiplied by 580,000 total
mRNAs per cell. Alternative totals are 200,000, 330,000 and 69,752.
[Tauber et al.](https://doi.org/10.1016/j.cell.2019.12.031) cite an
approximately 200,000 HeLa estimate and borrow 330,000 from U2OS for
a conservative scenario. The lower scenario is the adjusted mean of
nine cells in [Walsh's related UCSD thesis](https://escholarship.org/uc/item/67q8w4hp),
Table 3.3. The capture method has substantial efficiency and calibration
uncertainty. The scales are scenarios, not a confidence interval.

Before opening Table 3, forecasts were saved for all 15,591 unique
Nagaraj-stock symbols. Scores use uppercase exact symbol matches and
exclude ambiguous names and nonpositive or missing observations.
The primary endpoint is the arithmetic mean of the two raw spot
counts per cell. The corrected spot counts and the subset detected
above background in both replicates are reported separately as
diagnostics. No target values fit the primary scales. The same genes
are used for all four scales. A common scale cannot change the rank
correlation.

At 580,000, 700 of 928 table genes match. The raw mean absolute log2
error is 1.775, RMSE 2.464 and Spearman correlation 0.833. The median
observed/predicted ratio is 1.141. Raw MAE is 1.987 at 330,000, 2.407
at 200,000 and 3.688 at 69,752. The 580,000 corrected-spot MAE is
1.651 and median ratio 0.933. Among 659 genes above background in both
replicates, raw MAE is 1.676 and median ratio 1.100. Median absolute
between-replicate log2 ratio is 0.157, with 90th percentile 0.606.
These are comparisons of gene-level means and do not establish an
absolute total mRNA count for the whole cell. The focal table records
missing targets explicitly. The gene-specific discrepancies can exceed
the uncertainty suggested by the overall median ratio.

## Reproduction

From this checkout, with the sc03 environment available

```sh
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.absolute_translation freeze
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.absolute_translation release /path/to/41592_2013_BFnmeth2657_MOESM348_ESM.xlsx
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.absolute_translation context
```

The first command reads only the development stock table. The second
extracts the selected columns and scores the frozen forecasts.
`outputs/absolute_translation` retains gene-level matches, exclusions,
scores and focal-gene coverage. The original workbook is available from
the publisher and is not vendored.

## Exploratory family-held-out correction

After releasing the Battich measurements, the `crossfit` command fits
bounded median (least-absolute-deviation) regressions of raw mean spot count
on a log2 scale. Five folds are assigned by SHA256 of the gene symbol with
a trailing numeric paralog suffix removed. This groups many numbered
paralogs, but does not identify all biological families. Each prediction
uses coefficients fit on the other four folds. This is exploratory
within-study cross-fitting after release, with no additional independent
validation. The measured target is mean detected spots per cell, with
possible nuclear detection and selection differences from whole-cell
transcript stocks.

Features are Nagaraj log2 stock, the difference from ENCODE HeLa TPM
converted to the same 580,000-copy scenario, distinct ENCODE zero and
missing indicators, and optionally log2 protein sequence length and a
length-missing indicator. Protein abundance is not used as a predictor.
ENCODE is joined by unique version-stripped Ensembl gene ID, with mean
replicate TPM. Zero TPM is an observation and does not establish absence.
The fixed midpoint is a separate unfit baseline. Coefficient bounds and
fold-specific coefficients are saved with the results.

On 700 positive matched targets, median absolute log2 error and Spearman
correlation are 1.177 and 0.833 for Nagaraj, 1.053 and 0.870 for the
midpoint, 0.765 and 0.832 for the Nagaraj-only fit, 0.683 and 0.868 for
the Nagaraj/ENCODE fit, and 0.683 and 0.869 with length. The latter adds
little here. Of the 700 targets, 626 have positive ENCODE TPM, 73 have
zero and one lacks a match. The 928 source rows and their match/background
status are retained separately. Results for the 659 targets above
background in both replicates and for each feature support are in
`crossfit_scores.csv`. No rank is meaningful on a one-gene subset.

The packing calculation holds the existing protein synthesis flux,
ribosome occupancy and protein lengths fixed while substituting each
candidate's template stock. Required active fraction is occupied
ribosomes times spacing in amino acids divided by templates times protein
length in amino acids. A value above one is impossible even if every
template is active under these assumptions. The explicit stocks are
replaced and the remaining bulk templates rescaled proportionally to
preserve the 580,000 total. This is a capacity scenario, not a prediction
of translation kinetics. The ENCODE fit has nine explicit genes above
current assumed active capacity and four above even all-active capacity.
For LDHA it gives about 214 templates and requires an active fraction of
0.956, versus 0.5 assumed. With length the estimate is about 189 and
requires 1.083. These constraints prevent directly substituting the
statistically improved stocks while holding the current fluxes fixed.
The unmodified runtime remains unchanged.

Reproduce with

```sh
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.absolute_translation crossfit
```
