# How much can the displayed Asn strips establish?

The band shift is visible in the two intervals that exceed even instantaneous pairing at the shared pool estimates. The displayed images cannot establish molecular fractions to the precision of the plotted points. This is an exploratory reading of the same experiment, performed after seeing the curves. It supplies no independent observations or fitting targets.

| Zhang Fig. S2 | Hours | Plotted Asn fraction | Upward shift in pixels | Range over 27 choices |
|---|---|---|---:|---:|
| C, 10 nM | 3–4 | 0.3243 → 0.9697 | 12.79 | 10.66 to 12.89 |
| C, 10 nM | 4–6 | 0.9697 → 0.8932 | −4.32 | −4.55 to −3.00 |
| A, 1 µM | 1.5–2 | 0.3393 → 0.8573 | 4.08 | 2.46 to 7.13 |

In [Zhang et al., 2020](https://doi.org/10.1261/rna.075556.120), the modified Asn band is higher. I identified the Asn strips and lane centers from the labeled [supplement, pages 2–3](https://pmc-oa-opendata.s3.amazonaws.com/PMC7430669.1/supp_075556.120_Supplemental_Figures.pdf). The [reader](migration.py) uses the native embedded JPEG pixels. It weights vertical position by the sum of positive differences between a threshold and the grayscale pixel values. The three color channels agree in these regions. Each adjacent pair uses the same settings, varying horizontal offset (−4, 0, 4 pixels), half-width (12, 16, 20) and threshold (200, 220, 235 of 255). The central setting is 0, 16, 220. A positive difference means an upward movement. [Every lane](observed/lanes.csv) · [Every interval](observed/shifts.csv)

At 10 nM, 52% and 28% of the central boxes at 3 and 4 hours are pure black. Compression, display clipping, lane position and signal shape can affect centroids. At 1 µM the centroid even moves upward at 3–4 h while the plotted fraction falls. The 27 choices measure sensitivity to reading geometry. They provide no biological replicates or calibration of band intensity. Raw, unsaturated replicate data would be more informative.

To reproduce from the checkout root, supply the original supplementary PDF. The script checks its SHA-256 and writes only numeric summaries. It needs NumPy, Pillow and pypdf.

```sh
python3 -B calibration/hela/qtrt_integration/gels/migration.py \
  /path/to/supp_075556.120_Supplemental_Figures.pdf /path/to/new-directory
```
