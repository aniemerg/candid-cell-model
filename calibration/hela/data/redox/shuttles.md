# Glucose-replete cytosolic NADH disposal

## HeLa measurements

Hanse et al. 2017 Fig. 1d follows transfer of deuterium from
[4-²H]glucose into M+1 malate and lactate in HeLa at 3, 6 and 12 h.
The cells were maintained in DMEM with 10% FBS. The figure shows
mean ± SD of triplicate samples from a representative experiment
repeated at least twice. Approximate readings and extractable SDs
are in hanse_fig1d.csv. The 6 and 12 h lactate error bars cannot
be resolved reliably. The plotted values are enrichment percentages,
not absolute fluxes. The result supports a route into malate, while
reversible MDH exchange and other malate sources prevent direct
identification of net malate-aspartate shuttle transport.
https://doi.org/10.1038/onc.2017.36
https://pmc.ncbi.nlm.nih.gov/articles/PMC5501748/

Run digitize_hanse.py with the PPM extracted from page 14 as documented
in its docstring. The vertical axis anchors are y=1890 at 0% and y=1108
at 25%. Pixel and image compression uncertainty is additional to SD.

## Model-inferred HeLa fluxes

Stern et al. 2023, Supplementary Table 10, reports CODE-MFA fitted
net fluxes and model-conditioned 95% confidence intervals. Selected
HeLa CCL-2 rows are copied in stern_hela_flux.csv. The signs follow
the reaction as written. In particular v111 is negative in the
cytosolic malate oxidation direction, implying NADH consumption by
the reverse reaction. Its best fit magnitude is 4.54 mM/h, compared
with 510.54 mM/h glycolytic GAPDH NADH production (v122). This is a
model-specific cytosolic MDH net flux, not a measured maximal shuttle
capacity. The nominal ratio is 0.89%, with correlated model uncertainty.
The separate aspartate/glutamate carrier v57 is 7.82 [5.35,17.82] mM/h.
Other uses of malate, aspartate and transport mean that these individual
rates cannot be assumed equal to a single completed shuttle flux.

The study cultured HeLa CCL-2 in 25 mM glucose DMEM, 4 mM glutamine,
10% dialyzed FBS at 37 °C and 5% CO₂. Tracing used 25 mM [U-¹³C]glucose
or 4 mM [U-¹³C]glutamine for 24 h. Cell counts and packed cell volume
were measured for normalization. Table 9 gives uptake and secretion
measurement bounds and Table 10 gives fitted fluxes in mM/h. The
network combines isotope labeling, concentrations, exchange rates,
growth requirements and thermodynamic constraints. It omits an
explicit glycerol-3-phosphate shuttle, so cannot establish a zero
G3PS flux or independently identify its capacity. The best-fit
v118 and v122 difference is 4.54 mM/h, closing the modeled NADH
balance through v111 in this particular fit. The model is sensitive to
network choices and cannot establish a unique kinetic law.
https://doi.org/10.1038/s41467-023-42824-z
https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-42824-z/MediaObjects/41467_2023_42824_MOESM1_ESM.pdf

## Separate non-HeLa evidence

Wang et al. 2022 used [4-²H]glucose, pool sizes, and exchange rates
to infer forward MDH1, GPD1/GPD1L and LDH activity. In H-Ras 3T3
cells with unattenuated glycolysis, the reported values are 2.23,
0.03 and 18.23 fmol/cell/min respectively. Their model attributes
about 89% of glycolytic NADH oxidation to LDH and 11% to MDH1 plus
GPD1/GPD1L. In PC3 the reported combined proportion was 75%.
This is a different cell type and an isotope-model estimate of
cytosolic enzyme activities. Reversible exchange and non-shuttle
malate pathways complicate inference of completed mitochondrial
shuttle flux. The fractions do not transfer directly to HeLa.
https://doi.org/10.1016/j.molcel.2022.07.007
https://pmc.ncbi.nlm.nih.gov/articles/PMC10134440/
