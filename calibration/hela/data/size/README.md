# HeLa protein size observations

## Age versus protein measurement

Ginzberg et al., *Cell size sensing in animal cells coordinates anabolic
growth rates and cell cycle progression to maintain cell size uniformity*,
[eLife 2018](https://doi.org/10.7554/eLife.26957).
[Figure 2 source archive](https://cdn.elifesciences.org/articles/26957/elife-26957-fig2-data1-v2.zip)
contains `DATA_HeLa_Exp3.mat`, `DATA_HeLa_Timelapse.mat` and MATLAB
figure scripts. The integrated forecast was frozen before the third
array element was extracted. The first two elements remain uninspected.

The experiment tracks HeLa birth by time-lapse and then fixes and stains
cells with SE-A647. Integrated fluorescence reports protein-associated
lysine signal in arbitrary units. It is not a calibrated mass in pg. The
same cell is stained once, so age-conditioned means are cross-sectional
and cannot establish an individual protein trajectory. Cell age is time
since the last division, not a fraction of a known future cycle.

The MAT file has parallel `Ages`, `Sizes`, `Gem`, `DNA` and
`NucArea` arrays of MATLAB cells. Pair observations by the same index
within the same cell array. The figure script selects element 3 and
converts age from 15-minute frames to hours. It bins in open intervals
of 10 frames, nominally 2.5 h, from 0 to 25 h. The first and last
included discrete frames in a bin are 2.25 h apart. The script plots
within-bin mean age and mean size with standard error. Its plotted x-axis
is 0–23 h. Exact bin boundaries are excluded by the source script.

The separate timelapse MAT file contains `CtrlsGoodTraces` and related
arrays for live nuclear-area traces. These are shape-dependent projected
areas. The authors trimmed the first 1.25 h of nuclear traces and ended
them at mitotic entry to reduce shape artifacts. Figure 2D relates nuclear
size to G1 length. It does not provide repeated protein staining.
Cell tracking requires an identifiable birth and cells that remain
trackable until fixation. These requirements can select against crowded,
migrating or poorly segmented cells. Age, cell-cycle stage and size are
correlated, and conditioning on stage changes the sampled population.

[Figure 1 source archive](https://cdn.elifesciences.org/articles/26957/elife-26957-fig1-data1-v2.zip)
also contains age, SE-A647 size and mAG-hGem stage observations for the
HeLa figure. It is a separate source archive and should not be presumed
to be a biological replicate of the Figure 2 sample without checking.

## Compartment protein density

Liu, Oh and Kirschner, *The uniformity and stability of cellular mass
density in mammalian cell culture*,
[Frontiers in Cell and Developmental Biology 2022](https://doi.org/10.3389/fcell.2022.1017499),
report HeLa cytoplasmic protein density 74.5 ± 5.2 mg/mL, nucleoplasmic
protein 81.9 ± 5.4 mg/mL and nucleolar protein 110.0 ± 5.9 mg/mL.
These are cell-to-cell spreads from live cultures measured over seven
weeks. The reported SD of daily means is 1.7, 2.2 and 2.1 mg/mL,
respectively. The cytoplasmic measurement has CV about 0.07. These are
compartment-specific concentrations in unperturbed cultured HeLa, not
total protein mass or a universal cytosol concentration.

The normalized Raman imaging method uses stimulated Raman scattering
at protein, lipid and water bands. Calibration and voxel normalization
are described in [Oh et al. 2022](https://doi.org/10.1073/pnas.2117938119).
Protein and lipid standards include BSA and DOPC. Intensities are
spectrally decomposed and normalized across components to reduce
illumination and scattering variation. The reported mass concentration
uses assumed pure-component densities. Instrument, calibration,
passage and medium changes contribute to between-day variability.
One mg/mL equals one fg/µm³. Estimating whole-cell protein mass requires
integrating concentration over each compartment's actual volume.
Applying the cytoplasmic concentration to the whole-cell volume would
ignore the nuclear and other compartments. No absolute pg conversion
of the SE-A647 age observations is supported by these measurements.

## Extraction after release

The Figure 2 archive SHA-256 is
`a858776cd0506072b893b065374e02e91584582eb5dd80246fa2c874721ade10`.
After the forecast is frozen and release is authorized, run
`python extract_ginzberg.py elife-26957-fig2-data1-v2.zip` with NumPy
and SciPy. The extractor retains source indices and source values from
the third MATLAB cell array without a size-based filter. All 5,537
source rows have finite values in the exported columns. The file carries
source indices, frame ages, age in hours, protein, geminin and DNA
fluorescence, and projected nuclear area. Earlier tracking and segmentation
selection are inherited from the source and cannot be reconstructed from
these endpoint rows. The MATLAB loader reads the container, but the
extractor does not export the first two elements.

## Replicate identity

Figure 2's MATLAB script selects element 3 of `DATA_HeLa_Exp3.mat`.
It does not label the meanings of elements 1 and 2. They have not been
exported or scored. Figure 1's separate archive contains
`Figure_1_DATA.mat`, with four cell-array elements. Its script explicitly
calls the index an experiment selected from replicates. The article
describes full biological repeats. The two archives may overlap, so
Figure 1 cannot be treated as an independent study or an unseen replicate
without checking the underlying sample identities. No numeric comparison
between archives was made.

## NoRI development input

`nori_hela_protein_density.csv` transcribes the live HeLa compartment
means and cell-to-cell SDs reported by Liu et al. in the text describing
Figure 1N–O. The SD of daily means is reported separately across seven
weeks. These are descriptive spreads, with shared calibration uncertainty.
The authors report instrument, passage and medium changes across days.
The nucleoplasm daily SD is printed with an apparent unit typo in the
article text; the surrounding values and CV indicate mg/mL.

For a three-compartment approximation, use disjoint cytoplasm,
nucleoplasm and nucleolus volumes in µm³. Protein mass in pg is

    0.001 × (74.5 V_cytoplasm + 81.9 V_nucleoplasm + 110 V_nucleolus).

The factor converts mg/mL to pg/µm³. A whole-nucleus volume includes
the nucleolus, so subtract the nucleolar volume before applying the
nucleoplasm concentration. The image-derived compartment measurements
need not cover the same material as the integrated proteome. The data
do not supply paired HeLa compartment volumes here. Use modeled volumes
as assumptions and retain an unrepresented-compartment term if needed.

At 250 pg, assigning all volume to one measured compartment gives a
purely algebraic volume range of about 2,273–3,356 µm³ at the reported
means. These extreme mixtures are not plausible cell geometries or
measured limits. Variation and calibration error broaden the range.
The density is an independent concentration constraint. The 250 pg
protein stock remains an assumed population-scale normalization.

Figure 1 archive SHA-256
`1b27cc929846f97c8b12393f6d0bdf1ddf0f8bb19936912ca3203bef1a5bdd1f`.
Its interval metadata is 15, 16, 15 and 15 minutes per frame for the four
experiment indices. The source script converts ages with the interval for
each experiment. The nominal plot spans 0–25 h and uses robust LOWESS
on all supplied age/size pairs. Actual observed support is reserved.

After forecast freeze, all four Figure 1 experiment arrays were released in
`hela_replicates.csv.gz`. Each row retains the experiment, source index,
frame interval in minutes, age in frames and hours, protein fluorescence
and the source's log-geminin value. The archive was extracted with
`python extract_ginzberg_fig1.py elife-26957-fig1-data1-v2.zip --experiments 1 2 3 4`.
No rows were filtered. The source already reflects tracking and imaging
selection. Experiment-specific fluorescence scales can differ.

`python compare_ginzberg_sources.py` produces `ginzberg_overlap.json`.
Figure 1 experiment 3 and Figure 2 element 3 have identical age and
protein values in the same order for all 5,537 rows. They represent the
same observations for this comparison. Other experiment pairs have no
exact age/protein matches except one between experiments 3 and 4.
An isolated numerical coincidence cannot identify a shared cell. The
diagnostic also reports size-only coincidences and approximate matches
after a scale estimated from shared-age medians. Close values can arise
by chance in a large sample, especially after scale estimation. The
different 16-minute interval of experiment 2 limits shared exact ages.
The source figure's LOWESS and stage-specific filtering differ from
the predeclared strict-bin comparison. Any score must state the binning
and normalization applied.
