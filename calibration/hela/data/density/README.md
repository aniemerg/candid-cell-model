# Independent HeLa growth observations

## Proposed 2D holdout

The MYPOP study, Communications Biology (2026), doi:10.1038/s42003-026-10272-2,
provides numerical figure source data in Supplementary Data 2 at
https://static-content.springer.com/esm/art%3A10.1038%2Fs42003-026-10272-2/MediaObjects/42003_2026_10272_MOESM4_ESM.xlsx
The workbook is accessible. The Fig. 6 sheet contains a HeLa untreated
series (Fig. 6b) and a WT/KO growth curve (Fig. 6c). Its time axes span
0–72 h in 6 h steps. Fig. 6b untreated and subsequently Fig. 6c WT were released after
their respective forecasts were frozen. Fig. 6c KO and the 3D chamber
outcomes remain withheld.

Fig. 6b uses untreated HeLa. The method describes 12-well
plates, quadruplicate samples, IncuCyte SX5 live-cell imaging and the
AI Cell Health module's object counts and live/dead classification. The
figure legend specifies object counts per image. The
plotted y-axis is Object count (%), and every untreated column starts at
100, consistent with normalization to its own baseline. Absolute counts
cannot be recovered from these data.
Acquisition is described at 2 h intervals for 72 h after transfection;
the figure's time axis is sampled more coarsely. The untreated group is
preferable to either transfected group for this comparison. Fig. 6c has
WT and knockout labels and an Object count (%) axis. The WT columns
are released separately in `hela_wt.csv.gz`. The article does not separately
specify the measurement protocol for the WT/KO growth curve. Its count
axis is normalized to 100 at time zero in each WT column. General culture methods give DMEM with 10% FBS or EMEM
with 10% heat-inactivated FBS, 37 °C and 5% CO₂. The text does not assign
one of these media explicitly to HeLa in the general statement.

Prespecify Fig. 6b untreated as the primary series and preserve individual
columns. Compare N(t)/N(0) with exp(k t), using the model's growth k in
h⁻¹. Report 0–48 h and 0–72 h log slopes and residuals, keeping wells
separate. A short post-seeding or imaging lag and object-count segmentation
can affect apparent growth. The figure columns alone do not establish
biological independence. Fig. 6c WT is a secondary series from the same study. Its biological
independence from Fig. 6b is unknown. Do not use the transfected or KO
conditions to infer untreated growth. No cell mass or protein synthesis
was measured by these counts. Population growth and individual cell
growth coincide only under balanced division with negligible death and
an appropriate age distribution.

## 3D lineage reference

Student and Staśczak, Scientific Reports (2026),
doi:10.1038/s41598-026-64787-z, used H2B-GFP HeLa in hydrogel chambers
with diffusive medium exchange, at 37 °C and 5% CO₂. Imaging was hourly
for a week. Fifteen chambers were analyzed; empty chambers and those
with early deaths were excluded. The authors report 22.7 ± 4.8 h
(mean ± SD) for measured cycle length and excluded the first generation
because its full cycle was unobserved. The reported pooled number is
already known. It is a lineage duration, not a population doubling time.
The study's final-count density grouping is confounded with generation
and prior proliferation. No universal contact-inhibition law follows.
Processed chamber workbooks and the source's 9–11 training / remaining
chambers test split are documented at
https://github.com/AlicjaStasczak/Cellular-automata-models .
No individual chamber measurements were inspected.

## Development reference

Jaluria et al., *Enhancement of cell proliferation in various mammalian
cell lines by gene insertion of a cyclin-dependent kinase homolog*,
https://pmc.ncbi.nlm.nih.gov/articles/PMC2164945/ , report maximum
specific growth rates during exponential growth of 0.027 ± 0.001 h⁻¹
for attached HeLa and 0.038 ± 0.002 h⁻¹ for suspension HeLa in
three independent bioreactor runs. Attached cells grew on Cytodex 3
microcarriers; DMEM contained 10% FBS, with a 24 h serum deprivation
before seeding. The authors compare distinct attached and suspension
lines under the same culture environment. These are peak rates and
the uncertainty notation is retained as published. The corresponding
doubling times at the central rates are 25.67 h and 18.24 h. These
already-exposed values are development context. They are not a matched
2D plate density-response experiment.

The released file `hela_untreated.csv.gz` contains time_h,
source_column and object_count_percent. The four source columns are kept
separate. Source workbook SHA-256 is in `release.json`.

The WT file has the same columns, with Excel source columns BW:BZ.
The source checksum and selection are recorded in `release_wt.json`.
Reproduce with `python extract_mypop.py --release /path/to/workbook.xlsx --series wt`.
