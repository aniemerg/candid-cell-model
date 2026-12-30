# HeLa PGK1 measurements

Jin et al. 2020, [Perturbation of phosphoglycerate kinase 1 (PGK1) only marginally affects glycolysis in cancer cells](https://doi.org/10.1074/jbc.RA119.012312), [PMC7212654](https://pmc.ncbi.nlm.nih.gov/articles/PMC7212654/). The files contain only the requested HeLa table rows. Figure 8A HeLa has been digitized as described below. Figures 8B/C, 11, 12 and 13 remain untranscribed.

## Tables

`table1_hela_nc.csv` transcribes the control HeLa intracellular metabolite concentrations from Table 1 in mM. The authors report means ± SD, n = 3, and say results were repeated in two independent experiments. The intracellular assay used extracted material and a separate well for cell count and size. These are estimated total cellular concentrations. They do not directly measure free cytosolic concentrations or distinguish compartments. Source `GA3P` is glyceraldehyde 3-phosphate. The matching siPGK1 row is in `table1_hela_sipgk1.csv`.

`table2_hela.csv` transcribes the HeLa-NC and HeLa-siPGK1 enzyme activity rows. Units are nmol/min/mg protein, means ± SD, n = 3. The triple star in the source is p < 0.001 for siPGK1 versus NC. The paper says experiments were repeated at least twice. Activities are lysate assay rates at saturating substrates, not intact-cell flux or turnover per active enzyme. The methods describe a reverse PGK assay among the saturating-substrate measurements and a separate forward PGK1 assay. The table labels its column simply PGK. Keep these assay directions distinct when using the values.

The cells were maintained in RPMI 1640 with 10% FBS at 37 °C and 5% CO₂. The source text spells the medium RMPI. The knockdown method describes negative-control or PGK1 siRNA, with fresh complete medium plus 8 mM glucose at 48 h after transfection and medium sampling at 1–6 h. These details describe the general assay method. Figure axes can extend to 8 h. The source does not state that all figure conditions had identical initial glucose.

`extract_tables.py` parses the article HTML and exports only the specified rows. It requires Beautiful Soup. Run it with the path to the PMC article HTML as its sole argument.

## Figure metadata for later comparison

Figure 8A shows glucose consumption and lactate generation in µmol/10⁶ cells over time, with axes spanning 0–8 h. It also shows relative rates for glucose, lactate and PGK. The caption calls these relative rates without explicitly defining the denominator in the methods. NC as the unit reference is an inference. Slopes of the cumulative cell-normalized quantities have units µmol/(10⁶ cells·h). Cell counts and biomass may change during the assay. The source does not provide a precise normalization formula for time-varying cell numbers.

Figure 8B compares estimated cellular PGK1 activity at cellular 1,3-BPG concentrations with cellular lactate generation, in nmol/min/mg protein. The PGK quantity is a kinetic estimate. Figure 8C reports fractions of lactate isotopologues after 6 h of labeled glucose exposure. The caption says 6 mM [U-¹³C₆]glucose and the methods say 8 mM, 48 h after transfection. The dose discrepancy remains unresolved. The caption reports means ± SD, n = 3.

Figure 11 compares HeLa-NC and HeLa-siPGK1 at 2, 4, 6 and 8 mM glucose. Time axes span 0–8 h. Panel A shows medium glucose and lactate concentrations, B and C glucose consumption and lactate generation, and D relative rates. Figure 12 compares 0, 1 and 2 mM glutamine with 0–8 h time axes. Its A and B show glucose consumption and lactate generation and C relative rates. Figure 13 uses approximately 12, 25, 45 and 55 × 10⁴ cells/well in 12-well plates, with 0–8 h time axes. A and B show glucose consumption and lactate generation and C relative rates. These labels are cells per well, not cells per volume. Captions for Figures 11–13 report means ± SD, n = 3. No quantitative outcomes from these figures are included.

## Released Figure 8A HeLa

`fig8a_hela.png` is the HeLa-only crop (0:538, 0:124) of the [PMC source JPEG](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/58db/7212654/2cfcf7c3e157/zbc9992023070008.jpg). The original 713 × 833 JPEG SHA-256 is `bc5ea057360fbbb274c126e51371003663eca19338ceae758a373b3ad30a9992`. The coordinates use its original pixel scale and top-left origin. `digitize_fig8a.py` records manually read marker centers and bar/error-cap coordinates and converts them to the plotted units.

`fig8a_hela_time.csv` contains the 1–6 h marker centers for both conditions. These are cumulative consumption or generation in µmol per 10⁶ cells. Fitted lines were not digitized. Time-course SDs were not resolved reliably and are omitted. The source reports means ± SD, n = 3. The glucose axis has 4 units across 84.5 pixels and the lactate axis 5 units across the same span. Position uncertainty of approximately 1–2 pixels corresponds to about 0.05–0.12 µmol/10⁶ cells. Small overlapping markers or error bars may add uncertainty.

`fig8a_hela_rates.csv` contains the relative glucose, lactate and PGK activity bars and approximate SDs read from the upper caps. The relative axis spans 0–1.5 across 86 pixels. NC is set to 1 based on the bar normalization inferred from the graph. The SDs are approximate and short caps are close to the pixel resolution. The source does not specify whether relative SDs were propagated from independent ratios or normalized replicates. These values are not absolute enzyme activities or independent observations of the time-course slopes. Table 2 is a separate lysate assay.
