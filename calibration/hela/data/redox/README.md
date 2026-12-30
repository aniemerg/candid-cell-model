# HeLa redox evidence

## Measurements

Sallin et al. 2018, Appendix 1 Table 3, reports cytosolic free NAD⁺
49.8 ± 2.4 µM in HeLa by TCSPC-FLIM with the calibrated NAD-Snifit
sensor. The uncertainty is the reported SD, not a confidence interval.
Cells were grown in high-glucose DMEM with GlutaMAX, 1 mM pyruvate
and 10% serum at 37 °C, 5% CO₂. This is the free oxidized pool.
It does not supply a paired NADH measurement.
https://doi.org/10.7554/eLife.32638.040
https://doi.org/10.7554/eLife.32638

Choe et al. 2025 Data S1, “Metabolite concentrations”, rows 7 and 12,
contains whole-cell extracted HeLa concentrations from isotope-standard
LC-MS. The baseline row gives 4.927 mM lactate and 0.06574 mM
pyruvate. The separate 1 µM oligomycin, 2 h row gives 6.808 mM and
0.1568 mM. Cells were cultured in DMEM without pyruvate, with 25 mM
glucose, 3.7 g/L bicarbonate and 10% FBS. The concentrations reflect
extracted pools, normalized by measured cell volume. The study reports
five replicates per sample group in its methods. Data S1 gives one
summary row per condition here without individual replicate uncertainties.
The baseline medium composition is nominal and the medium at harvest
can differ. The oligomycin condition is development context only.
https://doi.org/10.1016/j.bpj.2025.03.037
https://authors.library.caltech.edu/records/308tx-01374

Røst et al. 2020 Table S2 provides five biological replicate
whole-cell HeLa S3 measurements in rich medium. The mean of the
displayed values is 33.24 mM lactate and 1.366 mM pyruvate, with
sample SD 4.50 and 0.226 mM respectively. The ratio of means is
24.33. The PDF rounds values to approximately three significant digits.
These are different cells and culture conditions from Choe, and
sampling and volume normalization may contribute to the difference.
https://doi.org/10.3390/metabo10020074
https://mdpi-res.com/d_attachment/metabolites/metabolites-10-00074/article_deploy/metabolites-10-00074-s001.zip

## Interpretation

Whole-cell extraction combines free and bound species and compartments.
It cannot directly determine the free cytosolic NADH/NAD⁺ ratio.
The lactate/pyruvate ratios are pool ratios, not net LDH fluxes.
The measured extracellular substrate ratio can approximate the cytosolic
ratio only under sufficiently rapid transport and near-equilibrium LDH.
Net glycolytic production and transport gradients can violate this assumption.

For the oxidation direction lactate + NAD⁺ ⇌ pyruvate + NADH + H⁺,
define r = [NADH]free/[NAD⁺]free. Under LDH equilibrium,
r = K_eq × ([lactate]/[pyruvate]) / [H⁺].
Mongeon et al. 2016 use K_eq = 8.66 × 10⁻¹² M for cells at 35 °C.
This gives r ≈ 8.66 × 10⁻⁵ × L/P at pH 7.0. Intracellular pH
is required, and the bath pH need not equal it. Temperature and
ionic strength affect K_eq. Applying this relation to extracted whole-cell
amounts is an additional unverified approximation.

The 2018 hepatocyte study’s reanalysis of Mongeon’s purified-protein
35 °C FLIM calibration is
τ = 2.343 − (2.343 − 1.527)/(1 + (r/0.003468)^1.774) ns.
The midpoint is 0.00017 × 20.4. This fit uses two-photon FLIM.
Chornyi uses one-photon FLIM and a different fitting procedure, so
absolute lifetime transfer is uncertain. Sensor occupancy can also
depend on absolute cofactor levels and the intracellular environment.
Do not use the intensity-response calibration for a lifetime measurement.
https://doi.org/10.1089/ars.2015.6593
https://pmc.ncbi.nlm.nih.gov/articles/PMC5041510/
https://doi.org/10.1152/ajpgi.00093.2017
https://pmc.ncbi.nlm.nih.gov/articles/PMC5866369/

In the forward LDH direction, one pyruvate and one NADH are consumed
per lactate and NAD⁺ formed. Glycolysis yields two cytosolic NADH
per glucose through GAPDH. The residual reducing equivalents can enter
shuttles or other reactions. Exported lactate is equal to net LDH
flux only at steady intracellular lactate and negligible other sources
and sinks. The inferred shuttle flux must respect these balances and
cannot be identified from lactate/pyruvate pool ratios alone.

## Extraction

`extract_choe.py` reads the original
`1-s2.0-S0006349525002115-mmc2.xlsx` file from the Caltech record.
Worksheet “Metabolite concentrations” columns P and Q are pyruvate
and lactate in M. The script converts to mM by multiplying by 1000.
`extract_rost.py` reads Table S2 after running
`pdftotext -layout "TableS2 Rost et al Jan2020.pdf" table.txt`.
It takes the five HeLa S3 replicate rows from each horizontal
panel and converts M to mM. The original PDF rounds values.
Only extracted CSVs and scripts are included.
