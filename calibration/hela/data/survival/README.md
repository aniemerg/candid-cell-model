# HeLa glucose withdrawal and cell death

Outcome values remain unexamined. Two primary sources offer directly measured
PI uptake rather than tetrazolium or ATP proxies.

## Levy et al., Nature Communications 2024

https://doi.org/10.1038/s41467-024-48386-y . Figure 1B is HeLa, with
complete-medium vehicle and glucose-starved vehicle at 48 h. The source
workbook is publicly accessible at
https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-024-48386-y/MediaObjects/41467_2024_48386_MOESM4_ESM.xlsx .
The “Fig 1” sheet has the vehicle groups in B9 and C9 and three replicate
rows. The figure also contains inhibitor groups, which are outside this
comparison. The legend identifies n=3 independent experiments and mean ± SD.

Cells were treated at roughly 50% confluence. Starvation was a medium
replacement with DMEM or RPMI containing no added glucose or sodium pyruvate,
then supplemented with 1 mM glucose and 10% dialyzed FBS. Thus the HeLa
contrast is severe glucose limitation, and the complete control may also
differ in pyruvate or serum. Do not equate it with a glucose-only change.
The methods describe harvesting attached and detached cells together,
resuspending in PBS with 1 µg/mL PI, and acquiring ≥50,000 events per
replicate on a CytoFLEX. Gating is described in Supplementary Fig. 9.
The endpoint is PI-positive fraction of the analyzed cell events, not the
fraction of initially plated cells that died. Exact gating and recovery
affect the denominator. This is one endpoint, not a time course.

## Ramírez-Peinado et al., Journal of Biological Chemistry 2013

https://doi.org/10.1074/jbc.M113.490581 and
https://pmc.ncbi.nlm.nih.gov/articles/PMC3798503/ . Figure 1A and 1B
show HeLa at 16 and 24 h, respectively. For glucose-only comparisons
use the 0 mM 3-methyladenine groups in the glucose-present and
glucose-absent sets. The figure reports means and SE of three experiments.
The source is a figure image rather than a verified downloadable numerical
table. Image digitization would introduce uncertainty.

Cells were rinsed with glucose-free DMEM and incubated in glucose-free DMEM
with 2 mM glutamine, antibiotics and 10% FBS dialyzed against PBS. Controls
received the same medium plus 25 mM glucose. Pyruvate is not specified in
the treatment passage. For PI viability analysis, floating cells were
combined with trypsinized adherent cells and analyzed by FACS after 1 µg/mL
PI for 10 min in PBS. The denominator is recovered analyzed cells, not
initially plated cells. PI uptake measures loss of membrane integrity and
misses early apoptotic PI-negative cells. Fig. 1A/B are separate time-point
experiments, with no demonstrated lineage tracking or accounting for cells
lost during collection.

Both studies use dialyzed serum and differ from routine 10% undialyzed-serum
culture. Their PI fractions cannot directly separate division, death and
clearance of dead cells in a population-count model. No outcome values were
transcribed. Workbook label inspection and figure-label inspection were
performed only to establish group identity and time support.

## Released Ramírez-Peinado Fig. 1A/B readings

`ramirez_peinado_2013_fig1ab.csv` records only the 0 mM 3-MA groups, at
25 mM glucose or glucose withdrawal. Figure 1A is 16 h and 1B is 24 h.
The original 693 × 1093 JPEG is
https://cdn.ncbi.nlm.nih.gov/pmc/blobs/7b97/3798503/9b295e298e7d/zbc0471365110001.jpg .
The x coordinates identify bar centers. We read the top of each black bar
and upper SE cap using the separate y axes in each panel. Panel A has
approximately 2.25 pixels per percentage point, panel B 2.04. The axis
baseline is about y=198 in both. Fraction = (baseline − bar top) / pixels per
percentage point / 100. The upper whisker gives the reported SEM, not the
between-replicate SD. The 24 h glucose-present whisker is too small to
resolve reliably and its SEM is left blank. The ±0.006 fraction reading
uncertainty is approximate image/calibration error, independent of SEM.
The chart is low resolution and values are approximate, not raw counts.
All Levy numerical outcomes remain held.

## Released Levy Fig. 1B vehicle data

`levy_2024_fig1b.csv` transcribes Fig 1 worksheet B10:B12 (with Glc Vehicle)
and C10:C12 (Glc strv Vehicle). B9/C9 contain group labels and A10:A12
contain replicate labels. Values are the source's percentage points; divide
by 100 to obtain PI-positive fractions. The complete medium glucose
concentration is left blank because the methods do not specify it in the
starvation comparison. The starved medium contains 1 mM glucose and no added
sodium pyruvate, with 10% dialyzed FBS. Replicate labels do not establish
paired statistical sampling across conditions. The worksheet is not raw
flow-event data, and the measured fraction is conditional on recovered,
gated events. Cell loss, debris exclusion and PI-negative early apoptosis
are not represented by a simple cumulative death probability.
