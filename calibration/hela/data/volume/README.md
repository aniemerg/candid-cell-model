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
