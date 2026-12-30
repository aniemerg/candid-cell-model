# HeLa uptake of the nucleoside

[Hung et al., Nucleic Acids Research 2023](https://doi.org/10.1093/nar/gkac1231),
[Fig. 4H–I, PDF page 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC9881137.1/PMC9881137.1.pdf#page=12).
The [article and supplemental methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9881137/)
describe wild-type and QNG1-knockout HeLa, serum-free OptiPro, 250 nM
queuosine for 24 hours. LC-MS/MS on the medium and a washed cellular
extract used 100 µL reconstitution and a factor of 20 for the medium
aliquot to represent 2 mL. The unit on the axes is pmol per preparation.
There is no matched count or compartment volume. A cytosol label on a
cell extract does not establish the free intracellular concentration.

The supplemental methods list a calibration interval of 0.001–3 µM
for Q-5′MP. The primary cellular bar corresponds to about 2.57 µM in the
reconstituted extract. The error cap is plotted but its interpretation
and the replicate count for 4H–I are unspecified in the caption. The
positive cap length is recorded separately from digitization precision.

## Extraction

The numerical forecasts were committed at cc9ba5450 before reading these
bars. The direction of the QNG1 effect was already known. No underlying
table of the bar values was found in the paper or its supplement.

Run `python3 -B extract.py PMC9881137.1.pdf .` with NumPy, Pillow
and Poppler. The native 2603 × 3305 image has four different scales.
Each is calibrated from the 0, 100, 200, 300 pmol ticks. A threshold on
the continuous vertical extent of dark pixels separates the bars from
the thinner whiskers. The right edge uses half-pixel coordinates.
Two pixels correspond to 1.8–2 pmol. The extra CSV decimals allow
reproduction. Use approximate amounts for interpretation.

Six bars are resolvable. Very small WT cellular Q and Q-5′MP signals
overlap the axis. The knockout q bars and extracellular Q-5′MP are
undetected or unreported. These entries have no fitted or scored zero.
The WT trace for released q and the knockout Q and Q-5′MP distinguish
different mechanisms. They do not justify a precise total recovery
correction. The visible sums are about 263 and 445 pmol respectively,
compared with the nominal input of 500 pmol. Unmeasured forms, handling
losses, starting conditions, matrix effects and well differences cannot
be separated by these endpoints.
