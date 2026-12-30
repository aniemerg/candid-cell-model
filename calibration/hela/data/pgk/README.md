# HeLa PGK1 measurements

Jin et al. 2020, [Perturbation of phosphoglycerate kinase 1 (PGK1) only marginally affects glycolysis in cancer cells](https://doi.org/10.1074/jbc.RA119.012312), [PMC7212654](https://pmc.ncbi.nlm.nih.gov/articles/PMC7212654/). The files contain only the requested HeLa table rows. Figure 8, 11, 12 and 13 traces and bars have not been digitized.

## Tables

`table1_hela_nc.csv` transcribes the control HeLa intracellular metabolite concentrations from Table 1 in mM. The authors report means ± SD, n = 3, and say results were repeated in two independent experiments. The intracellular assay used extracted material and a separate well for cell count and size. These are estimated total cellular concentrations. They do not directly measure free cytosolic concentrations or distinguish compartments. Source `GA3P` is glyceraldehyde 3-phosphate. Table 1 siPGK1 values remain untranscribed.

`table2_hela.csv` transcribes the HeLa-NC and HeLa-siPGK1 enzyme activity rows. Units are nmol/min/mg protein, means ± SD, n = 3. The triple star in the source is p < 0.001 for siPGK1 versus NC. The paper says experiments were repeated at least twice. Activities are lysate assay rates at saturating substrates, not intact-cell flux or turnover per active enzyme. The methods describe a reverse PGK assay among the saturating-substrate measurements and a separate forward PGK1 assay. The table labels its column simply PGK. Keep these assay directions distinct when using the values.

The cells were maintained in RPMI 1640 with 10% FBS at 37 °C and 5% CO₂. The source text spells the medium RMPI. The knockdown method describes negative-control or PGK1 siRNA, with fresh complete medium plus 8 mM glucose at 48 h after transfection and medium sampling at 1–6 h. These details describe the general assay method. Figure axes can extend to 8 h. The source does not state that all figure conditions had identical initial glucose.

`extract_tables.py` parses the article HTML and exports only the specified rows. It requires Beautiful Soup. Run it with the path to the PMC article HTML as its sole argument.

## Figure metadata for later comparison

Figure 8A shows glucose consumption and lactate generation in µmol/10⁶ cells over time, with axes spanning 0–8 h. It also shows relative rates for glucose, lactate and PGK. The caption calls these relative rates without explicitly defining the denominator in the methods. NC as the unit reference is an inference. Slopes of the cumulative cell-normalized quantities have units µmol/(10⁶ cells·h). Cell counts and biomass may change during the assay. The source does not provide a precise normalization formula for time-varying cell numbers.

Figure 8B compares estimated cellular PGK1 activity at cellular 1,3-BPG concentrations with cellular lactate generation, in nmol/min/mg protein. The PGK quantity is a kinetic estimate. Figure 8C reports fractions of lactate isotopologues after 6 h of labeled glucose exposure. The caption says 6 mM [U-¹³C₆]glucose and the methods say 8 mM, 48 h after transfection. The dose discrepancy remains unresolved. The caption reports means ± SD, n = 3.

Figure 11 compares HeLa-NC and HeLa-siPGK1 at 2, 4, 6 and 8 mM glucose. Time axes span 0–8 h. Panel A shows medium glucose and lactate concentrations, B and C glucose consumption and lactate generation, and D relative rates. Figure 12 compares 0, 1 and 2 mM glutamine with 0–8 h time axes. Its A and B show glucose consumption and lactate generation and C relative rates. Figure 13 uses approximately 12, 25, 45 and 55 × 10⁴ cells/well in 12-well plates, with 0–8 h time axes. A and B show glucose consumption and lactate generation and C relative rates. These labels are cells per well, not cells per volume. Captions for Figures 11–13 report means ± SD, n = 3. No quantitative outcomes from these figures are included.
