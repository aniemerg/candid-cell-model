# HeLa growth measurements

## Dry mass trajectories

Liu, Oh, Peshkin and Kirschner, *Computationally enhanced quantitative phase microscopy reveals autonomous oscillations in mammalian cell growth*, PNAS (2020), [doi:10.1073/pnas.2002152117](https://doi.org/10.1073/pnas.2002152117). The source is [Dataset S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC7959529.1/pnas.2002152117.sd01.xlsx), sheet `Sheet 1-HeLa normal`. The article is distributed under CC BY-NC-ND 4.0. The files here are a tabular extraction of the reported measurements and event labels.

Normal adherent HeLa cells were imaged by quantitative phase microscopy on fibronectin-coated plates in DMEM with 10% FBS, antibiotics and sodium pyruvate. The source reports 30-minute imaging for the main trajectories. Its processing removed measurements immediately after birth and before mitosis, discarded tracks with a single gap above 3 h or total gaps above 6 h, and linearly interpolated remaining gaps. The workbook does not identify interpolated points. It considered tracks starting less than 3 h after birth and ending less than 1 h before mitosis to cover a full cycle. The provided points should therefore not be treated as independent raw measurements.

Development includes whole experiments `Expt #1` and `Expt #2`. `Expt #3` is reserved as an entire experiment for a forecast fixed before its numeric observations are extracted. No treatment, fixed-cell, 15-minute or RPE1 sheets are used.

`development_mass_trajectories.csv.gz` contains `experiment`, `cell_id`, `movie_h`, `since_birth_h`, `dry_mass_pg` and `event`. Times are hours from the source movie origin or from the labeled Birth event, respectively. Event-only rows may have blank mass. Cell IDs retain the source labels. Birth, G1/S and Division are the source event labels. `development_mass_cells.csv.gz` contains one row per cell with movie event times, the difference Division minus Birth in hours, first and last usable mass times, endpoint censor flags and the count of mass points. A flag of 1 means the first/last mass observation does not reach the corresponding labeled event, or the endpoint is missing. These flags describe mass coverage, not missing event labels.

Dry mass is a whole-cell optical estimate in pg. It includes non-protein solids and does not measure water or cytosolic volume. Its within-cell growth ratio can constrain a mass growth law. Inferring volume from it requires a separate dry-mass-density assumption, potentially varying with phase. Birth-to-division time is a lineage quantity. Population growth rate equals ln(2) divided by a representative doubling time only under additional population assumptions, including stable growth and negligible loss. Do not add a size-doubling term again to a growth term that already represents it.

## Whole volume by phase

Venkova et al., *A mechano-osmotic feedback couples cell volume to the rate of cell deformation*, eLife (2022), [doi:10.7554/eLife.72381](https://doi.org/10.7554/eLife.72381), [Figure 1 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC9090331.1/elife-72381-fig1-data1.zip), Figure 1A workbook `volume_area_HeLa_hgem-mCherry_cell_cycle.xlsx`. Article CC BY 4.0. Whole-cell volume was measured by fluorescence exclusion microscopy in HeLa hGeminin-mCherry cells, with spreading area measured by phase contrast. The authors examined cells at defined windows after mitosis or G1/S. These measurements are distinct from the paper's acute spreading and osmotic perturbations.

`volume_phase_snapshots.csv.gz` records phase bin, original workbook row, whole volume in µm³ and projected area in µm². The source describes the same group at multiple times, but these columns do not provide explicit cell identifiers. Do not infer individual trajectories or pair cells by row. The bins are phase-conditioned distributions, and changes in their medians are not necessarily growth rates for an individual cell. Neither whole volume nor projected area is cytosolic volume. Compartment fractions require separate evidence.

## Extraction

The source checksums are pinned in `extract.py`. From this directory, with Python and openpyxl available, run `python extract.py /path/to/pnas.xlsx /path/to/fig1.zip development`. For the reserved experiment, replace the last argument with `reserved` only after freezing the forecast. This writes separate `reserved_mass_*.csv.gz` files. The original workbooks are not stored here.
