# HeLa biomass and size evidence

`absolute_scalings.csv` transcribes published population summaries and
explicitly labeled conversions. These are different preparations and assays.
The rows are not independent observations when derived from the same study.
No whole-cell fluorescence is interpreted as absolute protein mass.

- Borle, J Gen Physiol (1969), Table III, [primary paper](https://doi.org/10.1085/jgp.53.1.43).
  The table reports 28 protein measurements and 100 diameter measurements.
  The meaning of the printed ± is not specified in the table, so it is
  retained without assigning SD or SEM. Protein per cell is 250.9 pg because
  µg per million cells has the same numerical value as pg per cell. The
  diameter-derived volume is πd³/6, converted from µm³ to pL. It is the
  volume of the mean-diameter sphere, not the mean of individual volumes.
  The protein-to-volume ratio combines separate measurements, without
  paired covariance.
- Fujioka et al., J Biol Chem (2006), [primary paper](https://pubmed.ncbi.nlm.nih.gov/16418172/),
  morphometric analysis. Thirty HeLa cells expressing nuclear RFP were
  imaged after trypsinization and suspension in PBS. Cell and nuclear
  diameters were treated as spheres. Cytoplasmic volume is whole volume
  minus nuclear volume, not specifically the soluble cytosolic phase.
- Mudrak, Rana and Model, [Cytometry A](https://doi.org/10.1002/cyto.a.23145)
  (first published 2017), Fig. 2A. Optical concentration from calibrated
  brightfield and thickness measurements. BSA calibration across 72 HeLa
  cells in four experiments gave q_p = 1.02 ± 0.2 rad/pg (SD).
  The reported 0.194 ± 0.018 g/mL is mean ± SD of 116 observations,
  including repeated imaging, not 116 independent cells. This is an
  apparent protein-equivalent optical estimate and can reflect other
  refractive material and calibration assumptions.
- Herzog et al., [Nature Communications (2024)](https://doi.org/10.1038/s41467-024-46056-7),
  Fig. 1c and methods. HeLa grown in high-glucose DMEM with serum,
  suspended and measured at 37 °C using a Coulter Z2 with a 100 µm
  aperture. Diameter range set to 9–24 µm. No additional Coulter gate is
  described. Eight independent repeats each involved >3,000 cells.
  Spherical volume was converted to wet mass with an assumed density of
  1.06 g/cm³. The reported 3.14 ± 0.26 ng is mean ± SD across repeats,
  not single-cell dispersion. Dividing by 1.06 ng/pL recovers the
  corresponding volume estimate. The 16–20 µm selection reported for
  cantilever measurements does not apply to the Coulter measurement.
  The authors find the live-cell cantilever mass substantially too low;
  it is unsuitable as a whole-cell mass normalization.

## Coulter source data and reserved observations

The public [workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-024-46056-7/MediaObjects/41467_2024_46056_MOESM4_ESM.xlsx)
contains the numerical source data despite the publisher link's Peer Review
File label. SHA-256
`3c706a663a4f4fb460ec23ec60c049d8d558e11dca472c7cd13d53912d79539c`.
The `Fig 1c` sheet has 255 axis bins in A3:A257 and eight repeat
histograms in B:I. The axis is wet mass in ng. Divide by 1.06 ng/pL to
obtain volume in pL. The axis includes bins outside the stated diameter
gate and does not imply observations in those bins. The published means
and SD describe repeat summaries, not single-cell values. The histogram
values remain sealed pending a forecast. `coulter_2024_axis.csv` contains
the axis only, reproducible with `python extract_coulter_axis.py
41467_2024_46056_MOESM4_ESM.xlsx`.

Fig. 2e reuses the living Fig. 1c cohort and also has chemically
crosslinked cells. Crosslinking causes volume shrinkage and is not a
weak physiological perturbation. The source's cantilever time courses
measure a method-dependent apparent mass, not trustworthy growth
trajectories for this purpose.

## Comparison to the reference stock

The model's 250 pg is a population-scale assumption from the 200–300 pg
range discussed by Dolgalev et al. The 0.94 pL is the Fujioka geometric
cytoplasmic volume, with 0.22 pL nuclear volume in that preparation. They
are not a matched whole-cell protein/volume measurement. Dividing all
250 pg by 0.94 pL gives 266 mg/mL but assigns nuclear and other protein to
the cytoplasm. For comparison, assigning 250 pg to whole-cell volumes of
1.16, 2.425 and 2.962 pL gives 216, 103 and 84 mg/mL respectively.
These are cross-study scenarios, not measured concentrations. The
2.425 pL model reference is from [Dolgalev et al.](https://doi.org/10.3390/ijms24032081).
Borle's population-level 250.9 pg and geometric 2.618 pL imply about
96 mg/mL. Agreement with the 250 pg prior does not establish independence
of its literature ancestry. The optical 194 mg/mL and NoRI compartment
estimates differ in calibration and material sampled. Avoid combining
them as if they measured the same quantity. The 0.94 pL reference is a
concentration conversion convention until cytosolic accessibility and
compartment volumes are separately constrained.

## Released development traces

`coulter_2024_repeats_1_6.csv.gz` contains columns B–G only, extracted with

    python extract_coulter_hist.py SOURCE.xlsx coulter_2024_repeats_1_6.csv.gz 1 2 3 4 5 6

The source's Fig. 1c y-axis is labeled **Normalized counts**. Values are
plotted heights, not integer cell counts or raw per-cell observations.
The normalization procedure is not specified sufficiently to recover
the original counts. Trace maxima are approximately one, with one
slightly above one. For a probability approximation one can normalize
the nonnegative heights by their sum within each repeat. If treating
heights as densities instead, integrate with the unequal mass-axis
spacing. Retain that convention when comparing predictions. The paper
reports mean ± SD across eight repeat summaries. H–I (repeats 7–8)
remain reserved and are absent from the released file.

The 250 pg in Dolgalev et al. is an average of literature sources
[18](https://doi.org/10.1038/nmeth.2834) and
[37](https://www.thermofisher.com/ru/en/home/references/ambion-tech-support/rna-tools-and-calculators/macromolecular-components-of-e.html).
It is not a new absolute measurement made in that study. The 2.425 pL
reference cites [Zhao et al.](https://doi.org/10.1002/nbm.1173).
The primary paper states approximately 2.6 pL from light-microscopy
diameters. [BioNumbers 103725](https://bionumbers.hms.harvard.edu/bionumber.aspx?id=103725)
attributes 2.425 pL to personal communication with the author, using
24 cells and a half-sphere assumption for bead-adherent cells.
The database's 1.198–4.290 pL range is derived from its radius summary,
not a measured population confidence interval.

After the revised prediction was frozen, H–I were released as
`coulter_2024_repeats_7_8.csv.gz`, extracted with

    python extract_coulter_hist.py SOURCE.xlsx coulter_2024_repeats_7_8.csv.gz 7 8

The two repeats share the same study and measurement procedure as the
development traces. They are held repeats, not an independent study.
