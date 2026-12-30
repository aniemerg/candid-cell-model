# HeLa energy measurements

These are separate experiments. Their values are not a single simultaneous
flux balance. Empty SD and n fields mean unavailable in this extraction.

## Sources

* Rodríguez-Enríquez et al. 2010, Table 1 and §2.1–2.5,
  https://doi.org/10.1016/j.biocel.2010.07.010
  (https://pubmed.ncbi.nlm.nih.gov/20654728/). HeLa cells grown in DMEM
  with 5–10% FBS, 37 °C and 5% CO₂. The hypoxia row follows 24 h
  preconditioning at nominal 0.1% atmospheric O₂. The authors measured
  glycolytic flux from lactate formation after adding 5 mM glucose to
  resuspended cells in Krebs-Ringer buffer, and oligomycin-sensitive oxygen
  consumption with a Clark electrode in air-saturated buffer plus 5 mM
  glucose. Thus these are assay fluxes after conditioning, not in situ
  hypoxic fluxes. ATP content is a measured stock per mg cell protein.
  Table values are mean, SD and number of preparations. The respiratory
  units are nanogram-atoms O per min per mg protein, numerically nmol
  oxygen atoms per min per mg. Divide by 2 for nmol O₂. The paper's
  estimated ATP contribution assumes 1 ATP per lactate and P/O = 2.5 per
  oxygen atom. No protein-to-cell conversion is measured in this table.
* Del Dotto et al. 2025, Fig. 1 and Methods,
  https://doi.org/10.1186/s10020-025-01378-0 . Parental HeLa, DMEM
  high glucose (25 mM glucose, 4 mM glutamine, 1 mM pyruvate, 10% FBS),
  37 °C, 5% CO₂. Fresh medium exchanged before the 24 h collection.
  The reported amounts are normalized to cell number in µmol per million
  cells. The figure shows mean ± SEM, n=3 biological replicates. The values
  here are approximate visual bar heights, not tabulated means or raw
  replicates. Divide by 24 for an interval-average rate, with uncertainty
  about the cell-count denominator as described by the authors. The paired
  lactate/glucose ratio is about 1.87 mol/mol. Other substrates and biomass
  formation mean this ratio need not be a glucose-specific tracer yield.
* Mulukutla et al. 2014, Fig. 3A and Materials and Methods,
  https://doi.org/10.1371/journal.pone.0098756.g003 and
  https://doi.org/10.1371/journal.pone.0098756 . ATCC-derived HeLa,
  DMEM with 4% FBS on microcarriers, 37 °C, 5% CO₂. HG and LG mean
  12 h preconditioning at 25 or 0.6 mM glucose, respectively. Washed
  cells were resuspended at 2 million cells/mL in 1 mL of test medium.
  Supernatants at 0, 2, 4 and 6 h were used for linear-regression rates.
  These are interval-average exchange rates. Fig. 3A uses diamond HG
  and square LG, in mmol per billion cells per hour. Multiplying by
  1000 gives nmol per million cells per hour. The text gives nominal
  intermediate doses 2, 3 and 4.5 mM. Raster x positions imply roughly
  2.3, 3.5 and 4.6 mM, so concentration uncertainty is material. Use
  nominal doses for the primary analysis and plot estimates as sensitivity.
  The plotted means are manually digitized approximations. Error bars
  are visible but their statistical interpretation is not specified in
  the caption, so no SD is assigned. Text rounds high and low endpoints
  to 0.31 and 0.05 mmol/billion/h. Fig. 3B lactate values are reserved.
* Abdeen et al. 2011, Fig. 4 passage X and Table 1,
  https://doi.org/10.3923/jbs.2011.124.134 . HeLa-S3 (DSMZ ACC161),
  serum-free adapted suspension, passages 96 h each. Fig. 4 plots
  living cell density and medium glucose and lactate in g/L during
  serial passages. The final passage is distinct from adherent HeLa.
  Time points are estimated from plotted spacing and the stated passage
  duration. Graph readings are coarse and the final decline in cell
  density makes a single exponential growth fit inappropriate. Table 1
  provides volumetric rates and maxima for other conditions, which must
  not be normalized using an endpoint cell count. Lactate mass basis is
  unspecified in the figure, so retain g/L unless explicitly assuming
  lactic acid equivalents.
* Wu et al. 2016, Fig. 3A–B,
  https://doi.org/10.18632/oncotarget.9746 . HeLa grown in RPMI-1640
  with 10% FBS at 37 °C, 5% CO₂. XF96 measurements in unbuffered DMEM
  distinguish glycolysis-associated proton generation and ATP-linked OCR.
  Values are graphical estimates of upper panels, mean ± SD (n=16)
  combined from two experiments. Proton flux is not directly glucose uptake.
  The paper estimates ATP flux using 1 ATP per glycolytic proton and
  5–5.3 ATP per O₂. Convert the reported rate to nmol per million cells
  per hour by multiplying by 6. This study's lactic-acidosis condition is
  reserved. Full article text returned reserved values incidentally during
  web retrieval, so it cannot be treated as a fully blind holdout.

## Graph reading

`digitize_figures.py` converts manually recorded pixel coordinates to
approximate values. It uses only the standard library and regenerates the
two graph CSVs. For Mulukutla, download the PLOS Fig. 3 large PNG via
https://journals.plos.org/plosone/article/figure/image?download=&id=10.1371%2Fjournal.pone.0098756.g003&size=large
The raster is 936 × 1757 pixels. View only its top panel (crop 0,0,936,850)
while developing. Axis y=705 is zero and y=32 is 0.4. The source image
contains the reserved lactate panel, which is excluded from the script.
For Abdeen, the linked PDF is https://docsdrive.com/pdfs/ansinet/jbs/2011/124-134.pdf
Rasterize PDF page 7 at 300 dpi with pdftoppm. Crop (335,1600,1205,2735)
to obtain the coordinate frame used by the script. Pixel coordinates and
rounded results are approximate, with no replicate-level error estimate.
No source binaries are included.
