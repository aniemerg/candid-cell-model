# HeLa adenylates and respiration

Each source is a separate experiment. The numbers in `pools.csv` and
`respiration.csv` are not a matched flux balance. An empty n means the
table does not specify one common sample count. SD and SEM are distinct.

## Whole-cell adenylates

Zhao et al. (2015), Table 1, https://doi.org/10.1074/jbc.M114.628701 .
HeLa, UPLC–ESI–MS/MS, reported mean ± SD, n = 12 as stated in the
table. P+ uses non-dialyzed serum and P− uses RPMI 1640 with 10%
dialyzed FBS for three passages (about one week). Cultures were grown
at 37 °C, 5% CO₂, with approximately 2 million cells per culture
at harvest. The methods section does not explicitly specify the
P+ base medium in the same sentence. Do not treat P− as glucose
withdrawal. The unit nmol per million cells is numerically fmol per
cell. The ratios of mean ATP and ADP are approximately 1.96 and
1.96 for P+ and P−. Energy charge calculated from the group means
is (ATP + 0.5 ADP)/(ATP + ADP + AMP), approximately 0.793 and
0.787. The mean of individual charges need not equal this value.

Xu et al. (2022), Supplementary Fig. 4l and Methods,
https://doi.org/10.1038/s41467-022-30362-z .
HeLa in DMEM with 10% FBS, vehicle or 2 µM MTX for 8 h.
LC–MS quantification against ATP and ADP standards and a counted
cell number. Intracellular concentration uses an assumed 2.5 pL
per cell. The source workbook contains four values for each
analyte and group. `xu2022_replicates.csv` transcribes the source
columns from the ATP and ADP blocks in the sheet named
"Suppl.Fig. 4l". Ordinals are column positions within each block
and do not establish pairing between analytes. Summary is the
arithmetic mean and sample SD (n−1 denominator). Numerical source
data are at https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-30362-z/MediaObjects/41467_2022_30362_MOESM4_ESM.xlsx .
The paper's text rounds ATP loosely to approximately 14 and 5 mM.
The source-data means are 11.84 and 4.30 mM. At the authors' assumed
volume, 1 mM corresponds to 2.5 fmol/cell and 1 µM to
0.0025 fmol/cell. These inferred amounts are substantially higher
than Zhao's measured amounts. Differences in extraction, calibration,
cell size and culture may contribute. Do not force a single
whole-cell pool to match both measurements exactly.

## Compartment ATP

Arai et al. (2025), Supplementary Table 2 and Fig. 3,
https://doi.org/10.1038/s41467-025-64946-2 .
HeLa ATCC CCL-2, DMEM with 10% FBS and 1% penicillin–streptomycin,
imaged at 23 °C. qMaLioffG fluorescence lifetime was converted
to ATP using a calibration curve in permeabilized HeLa cells.
Table values are mean ± SD in mM, with cytoplasm and mitochondria
measured separately. Fig. 3e reports 24–39 cells from three
independent dishes for its comparisons without a basal compartment
n breakdown in the table. These are sensor-derived local
concentrations, not total cellular ATP amounts. Compartment
volumes and the relation between free and extractable pools are
not established here. Glucose concentration in the DMEM is not
specified in the cited culture description.

## Oxygen consumption

Herst and Berridge (2007), Table 1 and §2.1, 2.6,
https://doi.org/10.1016/j.bbabio.2006.11.018 .
HeLa parental, not HeLaS3. Cells grew exponentially in RPMI-1640
with 5% FBS, 2 mM GlutaMAX and 1 mM pyruvate at 37 °C, 5% CO₂.
Oxygen was measured with a Clark electrode in fresh complete
RPMI after resuspension at 2.5 × 10⁷ cells/mL, 37 °C. Table values
are mean ± SEM of three to six separate experiments. The
mitochondrial component is operationally myxothiazol-sensitive
oxygen consumption. Cell-surface and residual oxygen consumption
were distinguished using extracellular NADH and myxothiazol.
The mitochondrial component is not specifically ATP-linked and
can include proton leak. No oxygen-to-ATP yield was measured.
One amol O₂/cell/s equals 3.6 nmol O₂/million cells/h.
Total and mitochondrial values therefore correspond to 96.70 and
90.90 nmol O₂/million cells/h. The components sum to total within
rounding. This assay is a distinct context from the ATP pools.

## Reserved series

Depaoli et al. (2018), Fig. 2C–F, https://doi.org/10.1016/j.celrep.2018.09.027 .
See `reserved.md` for input conditions and exposure. No numerical
outcomes from the reserved panels are included in these files.

## Additional flux capacity evidence

The 2024 PNAS study, https://doi.org/10.1073/pnas.2409509121 ,
provides the numerical current-study HeLa row in
https://github.com/DenisTitovLab/WarburgEffectModel/blob/main/Data/mammalian_experimental.csv .
The authors report 0.005762 µmol O₂/(mg protein min) and
0.023523 µmol lactate/(mg protein min), converted to 0.34572
and 1.41138 mmol/(g protein h). The first is maximal uncoupled
mitochondrial OCR after subtracting nonmitochondrial respiration.
The second is a 4 h linear-regression extracellular lactate rate.
They are separate assays. The oxygen assay uses Seahorse XFe24
with a DMEM-based assay medium and dialyzed serum. The lactate
assay uses a different plate format and medium collection. The
paper normalizes by counted cells and protein concentration per
cell volume. No per-cell flux conversion is made here because the
protein mass per cell is not given in the source row. The source
also infers a glucose equivalent of 0.76331 mmol/(g protein h)
from lactate/2 + oxygen/6. This is a stoichiometric estimate
combining capacity and release, not measured glucose uptake or a
matched basal glucose balance. It assumes glucose is the source
of both fluxes and excludes biomass diversion. No uncertainty is
provided in the source row.
