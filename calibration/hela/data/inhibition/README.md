# HeLa LDH perturbation evidence

Niu, Chen, Crawford and Patti, *Transport-exclusion pharmacology to localize lactate dehydrogenase activity within cells*, Cancer & Metabolism (2018), [primary paper](https://doi.org/10.1186/s40170-018-0192-5), [open full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6290536/).

## Reserved comparison

Figure 2b is extracellular lactate after 6 h, normalized to vehicle. The nominal treatments are vehicle, 50 mM oxamate and 75 µM GSK-2837808A. The caption reports three biological replicates per group. The lactate production assay methods specify approximately 7 × 10^5 cells seeded per 12-well, overnight attachment, washing, and replacement with FBS-free medium containing 1 g/L D-glucose (approximately 5.55 mM). Vehicle and both treatments have DMSO present. General drug methods specify 1% DMSO unless otherwise stated, 37 °C and 5% CO₂. The assay does not supply a cell count at harvest or absolute lactate release per cell in the plot. Normalization does not determine the underlying per-cell flux or intracellular inhibitor concentration.

Oxamate competes with pyruvate and GSK-2837808A competes with NAD at LDH in the authors' diagram. The extracellular endpoint is a functional output, not a direct measure of intracellular LDH occupancy or residual activity. The caption says the chosen doses achieved similar lactate output, so the direction of the comparison is already exposed. Numeric bar heights and error bars were reserved until forecasts were saved. See niu_fig2b.csv for the released values. No target-engagement fraction should be inferred from the nominal bath dose.

## Separate tracing comparison

Figure 4 uses 5 mM glucose and 3 mM uniformly ¹³C-labeled lactate, with the same nominal drug doses or vehicle for 24 h, 0.3% DMSO and three cultures per group. Whole-cell extracts are analyzed by LC/MS. The endpoint is fractional isotopologue labeling of TCA intermediates, not net lactate uptake or a compartment-resolved flux. The caption exposes the direction of its main comparison, so this is a separate, partially exposed candidate and not a blind validation. Its numeric outcomes remain reserved.

## Related assays

Figure 5 measures LDH activity in homogenized purified HeLa mitochondrial preparations. This is a different preparation and cannot establish whole-cell target engagement. Figure 3 measures respiration in isolated mitochondria with lactate substrate and is likewise not a basal intact-cell oxygen flux. The authors' localization interpretation depends on drug access and fractionation assumptions.

## Released Figure 2b

niu_fig2b.csv contains approximate mean extracellular lactate normalized to vehicle and the SD inferred from the upper error caps. Vehicle is defined as 1 by normalization. The paper's statistical methods specify means ± SD and the caption gives n=3. The bar comparison marked n.s. is oxamate versus GSK. The figure does not show individual replicates. No curve fitting or smoothing is involved.

digitize_niu.py records manually located pixel coordinates in the original 708 × 488 Fig2_HTML.jpg. The linear y-axis is 0 at y≈458.5 and 1.2 at y≈291.25. One pixel is approximately 0.0072 normalized units. The plotted means and cap heights are approximate, and the ratios should not be interpreted as fractional LDH catalytic activity. Figure 4 isotope outcomes remain reserved. Earlier caption exposure disclosed the qualitative similarity of the two treatments.
