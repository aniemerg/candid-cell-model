# HeLa intact-cell respiration

Hayes et al. 2020, [Queuine Micronutrient Deficiency Promotes Warburg Metabolism and Reversal of the Mitochondrial ATP Synthase in Hela Cells](https://doi.org/10.3390/nu12030871), [PMC7146442](https://pmc.ncbi.nlm.nih.gov/articles/PMC7146442/). This package releases Figure 3C–E only.

## Conditions and interpretation

HeLa cells were cultured without added queuine or with 1 µM queuine for 48 h. The study describes induction of deficiency by at least three passages in UltraCULTURE serum-free medium with 2 mM L-glutamine and antibiotics. Cells were harvested and resuspended in MiR05. Figure 3B's caption states 4 × 10⁶ cells per chamber of an Oroboros Oxygraph-2K. The methods specify 37 °C and at least 2 × 10⁶ cells/mL. The measurement is therefore in a respiration buffer after harvesting, with normalization to cell count. It is not a direct rate measurement in the original culture medium.

C is basal oxygen consumption. D is oligomycin-insensitive respiration, described as leak or state 4o. E is oligomycin-sensitive respiration, described as ATP turnover. All three axes use pmol O₂/s/10⁶ cells. E is an oxygen-consumption equivalent associated with ATP synthesis, not a direct molar ATP production rate. Converting it to ATP requires an independently justified ATP/O convention and coupling assumption.

The methods describe determination of non-mitochondrial oxygen consumption. They do not fully specify the correction convention for each plotted parameter. The digitized C minus D is about 52.7 and 41.7 pmol O₂/s/10⁶ cells for q− and q+, respectively, while E is about 45.3 and 33.7. Consequently, the displayed C and D cannot simply be subtracted to reproduce E. A residual oxygen correction is a possible explanation, with the exact arithmetic unresolved from the methods. Use E as plotted when comparing this endpoint. Do not infer a measured ATP/O ratio from these panels.

The caption reports mean ± SD for triplicate samples and n = 3. The source does not clearly specify the hierarchy of those replicates. No paired observations or covariance are available for propagating a difference or ratio.

## Digitization

The source is the [published Figure 3 image](https://pmc-oa-opendata.s3.amazonaws.com/PMC7146442.1/nutrients-12-00871-g003.jpg), 733 × 661 pixels, SHA-256 `b600087a6cacead180e70234a693681a49970479f869dee7bfea4c9d7f3f3c76`. Only C–E crops are included. Their original image boxes are C (0, 375, 115, 525), D (115, 375, 230, 525), E (230, 375, 350, 525). White bars are q− and gray bars q+.

`fig3_cde.csv` contains approximate means and SDs, read from the bar top and upper error cap. `digitize_fig3.py` reproduces the calculations from manually read crop-coordinate landmarks and linear scales between zero and the upper labelled tick. `pixel_halfwidth` is an allowance of ±2 native pixels in the plotted units, not a confidence interval. Line width, JPEG compression and tick calibration can add systematic error. Extra CSV decimals preserve the coordinate calculation. The SD estimates have their own reading uncertainty and should be treated as approximate.
