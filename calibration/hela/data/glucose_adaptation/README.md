# HeLa glucose-response study metadata

## Direct-count candidate — Sci 2025

“The Response of Cell Cultures to Nutrient- and Serum-Induced Changes in the Medium,”
https://doi.org/10.3390/sci7030105 . Full text
https://www.mdpi.com/2413-4155/7/3/105 . Figure 1 is a HeLa growth curve; caption
says cells were counted at equal intervals. Figure axis labels are time (h)
with ticks 24, 48, 72, 96 and cell concentration (×10^4 cells/mL). These are
axis ticks, not independently verified observation times. No numerical cell
counts have been extracted. Table 1 defines MC as 4.5 g/L glucose, 10% FBS
and M2 as 1 g/L glucose, 10% FBS. With glucose molecular weight 180.156 g/mol
these are approximately 24.98 and 5.55 mM. M1/M3 and M4/M5 also vary serum
and are unsuitable as glucose-only contrasts unless serum is matched.

Methods §§2.1–2.2 describe HeLa CCL-2, Lonza DMEM, 2 mM glutamine,
100 U/mL penicillin, 100 µg/mL streptomycin, GIBCO heat-inactivated FBS,
37°C and 5% CO2. The paper does not give the Figure 1 seeding density,
counting instrument, culture volume, viable-count definition, medium exchange
schedule or replicate number. The 2 × 10^4 cells/mL in §§2.3–2.6 is specified
for separate assays and cannot safely be assigned to Figure 1. Source raw data
are offered on request. Figure digitization would add measurement error and
cannot establish the unknown seeding count or actual time-varying glucose
concentration. Low glucose is not complete withdrawal.

The article's prose and search snippets exposed qualitative direction and
the 96 h time reference. No count magnitudes were extracted. This is therefore
a partially exposed candidate, not a fully blind forecast. Use only after
forecast freeze and authorization for any numerical figure extraction.

## Secondary metabolic-proxy candidate

Prasad et al., “Effect of differential deprivation of nutrients on cellular
proliferation, oxidative stress, mitochondrial function, and cell migration in
MDA-MB-231, HepG2, and HeLa cells,” 3 Biotech (2023),
https://doi.org/10.1007/s13205-023-03759-w ,
https://pmc.ncbi.nlm.nih.gov/articles/PMC10495304/ . Fig. 1C compares HeLa
under 5.5 versus 0 mM nominal glucose with 4 mM glutamine and 1 mM pyruvate
matched, 2.5% FBS, 24/48/72 h from medium replacement. The HeLa cells came
from NCCS Pune and were adapted overnight to lower serum after growth in
high-glucose DMEM with 10% FBS. MTT absorbance at 570 nm is a metabolic
viability proxy, not a direct count or protein synthesis rate. The assay used
three independent experiments with n=3. The figure is expressed relative to
physiological-glucose control at each time. Figure results remain unextracted;
the supplement is a DOCX. Serum may contribute residual glucose and other
substrates. Changes in reduction per cell confound interpretation as growth.

## Levy et al. exclusion

https://doi.org/10.1038/s41467-024-48386-y . The accessible source workbook
is https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-024-48386-y/MediaObjects/41467_2024_48386_MOESM4_ESM.xlsx .
Its existence and sheet labels were inspected, without numeric outcomes.
The article's global protein synthesis assay in Fig. 2A is HEK293 and its
Fig. 2B EdU is MEF. HeLa evidence in Fig. 1 includes cell-death measurements,
which do not directly constrain synthesis or division. “Starvation” medium
in this study contains 1 mM glucose, no pyruvate and 10% dialyzed FBS, so it
also differs from a glucose-only removal. Do not use these endpoints as a
matched HeLa translation measurement.

### 24 h conditioning anchors

`sci_2025_anchor_24h.csv` contains approximate graph readings only, MC and
M2. The graph uses distinct dark blue and dark green series respectively.
The source image is
https://mdpi-res.com/sci/sci-07-00105/article_deploy/html/images/sci-07-00105-g001.png .
The axis was calibrated from the printed tick labels. At 24 h the blue
marker center and the green trace at the tick were read by pixel position,
then converted from units of 10^4 cells/mL. The ±3,000 cells/mL values are
conservative reading uncertainties, not biological SDs or confidence
intervals. Marker overlap/line width and the ambiguous counting procedure
limit precision. No 48–96 h values are recorded here.

### Correction to 24 h anchor

The original locked anchor file is preserved. Its MC value mistakenly used
the center of a blue rectangle. Inspection of the first-time-group crop shows
a blue bar extending from the baseline, whose top is at approximately
6.5 × 10^4 cells/mL. Use `sci_2025_corrected_24h.csv` for the corrected
conditioning anchor. M2 is a green line, read at the 24 h tick. This unusual
mixed bar/line encoding and the lack of raw data warrant caution.
