# Mulukutla 2014 Fig. 3B release

Source https://doi.org/10.1371/journal.pone.0098756.g003 and Methods
https://doi.org/10.1371/journal.pone.0098756 . The panel was released
after the initial carbon forecasts were committed. The original large PNG
was retrieved from
https://journals.plos.org/plosone/article/figure/image?download=&id=10.1371%2Fjournal.pone.0098756.g003&size=large .
The full raster is 936 × 1757 pixels. Crop (0,850,936,1757) to reproduce
the coordinates in `digitize_release.py`. The image is not redistributed.

The diamond is HG history and the square LG history. The caption and
Methods describe 12 h at 25 or 0.6 mM glucose before washing and
resuspension at 2 million cells/mL in 1 mL. The same supernatant
sampling schedule is 0, 2, 4 and 6 h for glucose and lactate. The reported
values are regression slopes in mmol per billion cells per hour.
Multiplying by 1000 gives nmol per million cells per hour. Doses 0.6, 2, 3,
4.5 and 25 mM follow the article text and are the matching keys for the
frozen predictions. The plot has an x-axis break before 25 mM.

The script records marker centers and visible error-bar endpoints.
The 25 mM bars were not discernible, so their endpoints are blank.
The caption does not define the error bars. No SD or replicate count is
inferred. The vertical scale uses the centers of the 0.1, 0.3, 0.5 and 0.7
axis labels, which give y = 742.65 - 938.5 × rate in crop pixels.
The graph has no horizontal grid or tick marks. Label alignment and
raster reading introduce systematic uncertainty of approximately
0.01–0.02 mmol per billion cells per hour. The marker centers and
error-bar endpoints are approximate. Scoring is unweighted, with a
separate ±0.015 axis-shift sensitivity.

At 0.6 mM, the HG lactate slope divided by the Fig. 3A glucose slope
is about 3.1 mol/mol. A glucose-only carbon balance cannot account for
that apparent ratio. Other medium carbon, stored material, slope and
normalization uncertainty may contribute. The figure does not establish
which explanation applies. The 2–25 mM ratios are approximately
1.63–1.74. The separate 3A and 3B measurements have unknown covariance.
