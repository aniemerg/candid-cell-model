# Independent HeLa live-volume evidence

[Zlotek-Zlotkiewicz et al., J Cell Biol 2015](https://doi.org/10.1083/jcb.201505056)
used fluorescence exclusion (FXm) to track whole-cell volume in live
adherent HeLa cells. The [open article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4657168/)
has a whole-cycle example in Fig. 1C and a separate mitotic close-up in
Fig. 1E. Fig. 1F–H summarizes mitotic trajectories. These are a distinct
publication from Cadart and Liu, although the Piel laboratory is shared
with Cadart. The provenance does not establish whether any raw observations
were reused across publications.

The figure provides graphical curves rather than a numeric table. The
source figure is [here](https://pmc-oa-opendata.s3.amazonaws.com/PMC4657168.1/JCB_201505056_Fig1.jpg).
Its SHA-256 is
`fed02640e466e9d27bdc2bd048dff52117aa2da5f1481bd7e4547c2a2d2aa6be`.
The full-cycle Fig. 1C plot uses an acquisition time coordinate in hours
with ticks at −10, 0, 10 and 20, and volume in µm³. Time zero is near
birth of the tracked daughter, and the next mitotic transition is near
20 h. The precise birth and rounding times are uncertain from the plot.
`zlotek_2015_anchors.csv` contains only two approximately digitized values
at 0 and 16 h. They are read from the blue curve, with a three-pixel
horizontal window and a median of selected blue pixels. One vertical
pixel corresponds to approximately 24.6 µm³ and one horizontal pixel
to 0.29 h. These are graphical resolution limits, not experimental
standard errors. Values near the division transition may be ambiguous
because parent and daughter curves overlap. No other Fig. 1C values
were released at the anchor stage.

The time axis in Fig. 1E and F is instead relative to mitotic rounding,
and Fig. 1G scales time to anaphase. The mean HeLa overshoot is
20.7 ± 0.7% SEM, n=60 cells across two experiments, relative to
volume at rounding. The rise accompanies rounding and declines before
anaphase. The sum of daughter volumes at birth returns approximately
to the mother’s volume at mitotic entry. A cell's transient swelling
therefore should not be translated directly into protein synthesis.

Supplementary Fig. S2 D–F reports HeLa paired relative volume and
quantitative-phase dry mass, normalized to 1 at swelling onset,
n=5 cells, N=1 experiment. Dry mass stayed approximately constant
while volume rose and density fell. The main Fig. 3 paired experiment
used HT29, so keep those contexts separate. Dry mass includes
nonprotein material and relies on a refractive increment of
0.180 µm³/pg. Fig. S2 C shows fitted distributions of newborn and
premitotic HeLa volumes. Fig. S2 A–B compares durations inside and
outside the chamber. These cross-sectional distributions are not
paired birth/division measurements.

After freezing the forecast, Fig. 1C was inspected. The blue curve is
one tracked lineage with a division drop, not two separately measured
daughter traces. After the drop, doubling the observed daughter is an
equal-partition assumption for comparison with combined-volume forecasts.
The purple pre-birth segment belongs to the preceding generation. The
graph is graphical evidence from one lineage and cannot establish
population-level prediction accuracy.

## Rounding-aligned timing diagnostic

Fig. 1F shows a mean of 25 adherent HeLa cells aligned at rounding.
Its annotated rise to peak is 39 minutes. The trace declines toward
its initial level over roughly the next 90 minutes. The original
0–60 minute smooth window in the frozen Fig. 1C forecast was
an assumption and appears too short on the falling side. The
`MitoticWater` law uses a smooth 39-minute rise and 90-minute fall.
The smooth shape and the return time are approximations. Fig. 1F is
a volume trajectory with ongoing growth, so its normalized shape
cannot uniquely identify water uptake and dry-mass accumulation.

Fig. 2B contains a separate prerounded, nonadherent H2B-mCherry
HeLa cohort, n=14, N=3, in the same publication. The reported
overshoot of 17.49% (SEM 0.88%) is already known from the caption.
Its time-series curve was released after the rounding law was frozen.
Fig. 2C repeats Fig. 1H and is not independent. Figure 2B has now been
graphically digitized for the context transfer. No quantitative validation credit is warranted
for the known amplitude or for reusing the same laboratory study.

The released Fig. 2B source is [the figure JPEG](https://pmc-oa-opendata.s3.amazonaws.com/PMC4657168.1/JCB_201505056_Fig2.jpg),
SHA-256 `50a021d1e8e4ac818db160548397b64bb5d1c86a8e7e82dd36f088c8f6793a53`.
The 10-minute grid is extracted near the plotted black mean using
graphical guides to avoid annotation marks. It is approximate and
does not recover individual cells. The plotted peak is marked at
54 minutes. Fig. 2B does not fully specify a comparable rounding
event for already-rounded cells, so the plotted time zero is used
as a provisional origin. The reported amplitude is compared separately
from the shape, which is normalized by the digitized peak excess.
Shape error includes late drift of mean volume below the initial
reference and therefore mixes growth and water dynamics.

For reproduction, retrieve the cited JPEGs and run
`calibration.hela.volume.release(source_fig1)`,
`rounding_diagnostic(source_fig1)` and
`release_nonadherent(source_fig2)` from the project environment.
The forecast uses no Fig. 1C observations at the scored times.
