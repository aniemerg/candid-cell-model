# Released response

Chornyi et al. 2023 Fig. 1A, wild-type HeLa cytosolic Peredox only.
https://doi.org/10.1016/j.freeradbiomed.2023.06.020
https://lirias.kuleuven.be/retrieve/b041e924-7b7d-492f-afeb-2762a9c6aaf8

The separate peroxisomal trace is outside the cytosolic comparison.
Routine culture uses high-glucose DMEM, 10% FBS, 25 mM HEPES,
37 °C and 5% CO₂. Before imaging cells were washed twice in PBS
and incubated for 10 min in phenol-red-, glucose- and FBS-free DMEM,
with 10 mM total sodium lactate plus sodium pyruvate at pH 7.2.
The plotted lactate/pyruvate dose ratios appear to be approximately
0.01, 0.1, 1, 5, 10, 50, 100 and 1000. These are inferred from
the horizontal plot positions and should be confirmed before scoring.
For a ratio q, nominal external concentrations are 10q/(1+q) mM
lactate and 10/(1+q) mM pyruvate.

The comparison is cross-sectional cytosolic mean fluorescence lifetime
in ps versus the external substrate ratio. FLIM uses 440 nm excitation,
500–550 nm detection, 37 °C, about 12 s per image, a three-exponential
tail fit and manually selected individual-cell cytosol ROIs.
The caption reports mean ± SD from 2–3 independent experiments,
with n denoting cells. The values are not fluorescence intensity divided
by baseline.
Methods 2.1 and 2.4 describe the conditions. The image has individual
cell variability. Plot means and error bars must be interpreted with
the figure caption when released. No raw numerical data file was located.

Exposure occurred when opening the PDF via the web tool. Its automatic
figure description included approximate response endpoints and dose
labels. These values were not digitized, saved or used for calibration.
The parent agent was informed before freezing predictions. Treat the
comparison as outcome-exposed, without claiming a blind holdout.
The parent committed its forecasts at 8ad8ece44 before release.
The extracted response is in chornyi_fig1a.csv. The digitizer uses
the gray cytosolic curve, and reads the bar ends as SD. The dose grid
is 0.01, 0.1, 1, 5, 10, 50, 100 and 1000. Ratios between labeled
major ticks are inferred from log-axis position. The other curve is
excluded. The RGB image has 1422 × 1884 pixels. Axis tick centers
are (y, ps) = (649, 1000), (420, 1500) and (192, 2000). Pixel
rounding and JPEG compression give a few ps of graphical uncertainty.
The printed n values count cells across 2–3 experiments, so SD/√n
is not an independent-experiment standard error.
Run digitize_chornyi.py with the PPM from PDF page 4 as documented
in its docstring.
