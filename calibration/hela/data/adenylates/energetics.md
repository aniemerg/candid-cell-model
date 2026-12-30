# Glucose-switch energetics

## API and ownership

`runs.hela.energetics` exposes `EnergyParameters`, `EnergyState`,
`make_energy_model`, `energy_fluxes`, `energy_derivative` and
`sensor_readouts`. Construct a model once with `make_energy_model()`.
Its `initial` state and the reference rates are defined at 10 mM
external glucose, HG history, and the assumed oxygen concentration.
`energy_fluxes(state, model, glucose_mM, surface_glut1_copies,
active_ldha_tetramers, oxygen_mM=None, residues_s=None)` returns
rates per cell per second. The two active protein inputs have the same
units as `carbon.two_state_flux`. Optional `residues_s` is requested
protein synthesis in residues/cell/s, with the default
16,998,412. ATP availability limits the realized rate. Supply the
actual requested synthesis from the cell's growth and turnover
calculation when available.

The state and derivative vectors use the order of the `EnergyState`
fields. Stocks are fmol/cell and derivatives are fmol/cell/s.
`MOLECULES_PER_FMOL` converts stocks or fluxes to molecules/cell or
molecules/cell/s. One nmol/(million cells h) equals 1 fmol/cell/h,
or 1/3600 fmol/cell/s. One fmol/pL equals 1 mM. The effective
non-matrix volume is 0.9 × 2.425 pL and the matrix volume is
0.1 × 2.425 pL. These volumes are assumptions for this projection,
not measured compartment volumes in the switch experiment.

The caller owns the stocks and the time integration. Apply
`energy_derivative` once to these stocks. It already includes
glycolytic ATP, oxidative ATP, ANT exchange, translation and the
reference other demand. Do not also apply these same reactions to
a second ATP stock. To incorporate other cellular ATP uses, replace
the effective other-demand term or subtract the added demand once
while recalibrating the reference closure. This module does not own
protein synthesis, protein turnover, glucose transporters or LDHA.
Its exchange rates are local approximations around the switch, not
a replacement for the carbon model over every glucose condition.

## Reference and assumptions

Zhao et al. (2015) Table 1 supplies the whole-cell ATP, ADP and AMP
amounts. Arai et al. (2025) Supplementary Table 2 supplies only the
mitochondrial/cytoplasmic ATP concentration ratio. Their absolute
concentrations disagree with a direct volume conversion of Zhao's
amounts. The primary projection uses Zhao's absolute amounts and
Arai's ratio to split ATP between two effective compartments. The
matrix ATP/ADP ratio of one and zero matrix AMP are assumptions.
Non-matrix space lumps unresolved cytoplasmic and nuclear space.
The separately frozen Arai-scale sensitivity uses both Arai ATP
concentrations with the assumed volumes, and scales ADP and AMP
by Zhao's whole-cell ratios. These are alternatives, not independent
measurements of all compartment pools.

Herst and Berridge (2007) Table 1 supplies 25.25 amol O₂/cell/s
of mitochondrial consumption. Its measured mitochondrial rate
includes leak. ATP/O₂ = 4.7 is an assumed effective yield, including
substrate-level equivalents. It is not measured in this preparation.
The low and high sensitivities use 4 and 5.3. The baseline assumes
oxygen at 0.2 mM and an oxygen half response at 0.001 mM. The latter
is an order-of-magnitude effective choice consistent with the
low oxygen affinity scale discussed in Wagner et al. (2011),
https://doi.org/10.1016/j.freeradbiomed.2011.05.024 .
The ADP, ATP, glucose and ANT half-response values are replaceable
assumptions. The ANT form is a bounded reversible exchange law
for matrix ATP plus cytosolic ADP against cytosolic ATP plus matrix
ADP. Its driving ratio and activity absorb membrane potential,
free nucleotide fractions and carrier abundance. They are not
identified HeLa constants. See
https://doi.org/10.1111/j.1742-4658.2009.07394.x for a detailed
potential-dependent ANT model.

Cytosolic adenylate kinase exchanges 2 ADP with ATP + AMP. Its
effective equilibrium constant is 0.28 for total modeled pools.
This is an assumed apparent constant that allows steady reverse
flux to recycle translation AMP at the chosen initial pools.
The free-species apparent equilibrium varies with pH and magnesium.
Golding et al. (1995), https://doi.org/10.1242/jeb.198.8.1775 ,
give 1.05 under one specified ionic condition. That value cannot
be inserted into this total-pool model without changing the initial
partition or introducing additional reactions. The effective value
is an important source of uncertainty.

The default translation request is 16,998,412 residues/s. Charging
uses one ATP to AMP per residue and GTP regeneration uses two ATP
to ADP equivalents per residue. Adenylate kinase recycles AMP,
giving four high-energy bonds per residue at steady state. Matrix
hydrolysis is assumed to consume 10% of reference mitochondrial
ATP. Other cytosolic hydrolysis is the remaining reference
production after translation and matrix demand. It is inferred
from steady closure, not measured maintenance. Both demands
saturate with ATP in this model. This is a simple availability
limit and omits active demand regulation. No separate growth ATP
cost is added on top of the requested protein synthesis. The
default request can be replaced as growth and protein turnover
change. On the 600 s switch timescale adenylate synthesis, loss,
growth dilution and division are neglected.

## Carbon and oxygen bookkeeping

The shared two-state carbon law supplies reference net glucose
entry and lactate fraction. A free glucose stock makes influx and
efflux explicit. Gross influx is chosen to recover the carbon-law
net at 10 mM. The efflux time constant, initial cytosolic glucose
and hexokinase response are assumptions. This transport approximation
is local to the 10-to-0 mM switch. It is not a fitted transporter
mechanism. A phosphorylated glucose stock receives one glucose
equivalent after an effective two-ATP investment. Its first-order
processing returns four ATP and two pyruvate, limited by available
ADP. The intermediate delay is assumed. Lactate consumes one
pyruvate per molecule and assumes sufficient NADH. Glucose
oxidation consumes one pyruvate and three O₂ per equivalent,
including the glycolytic reducing equivalent. An additional
first-order pyruvate sink accounts for unassigned carbon.
Its molecular products are unresolved.

A finite endogenous reserve supplies oxygen-equivalent reducing
substrate when glucose-derived pyruvate cannot meet respiratory
demand. It is measured in fmol O₂ equivalents, not identified
as a particular metabolite. The default is 300 s of reference OCR,
with a maximum rate twice the reference OCR. No external reserve
supply is assumed. The reserve is not consumed at the reference,
where glucose-derived substrate supplies OCR. Its chemical identity,
size and mobilization are unmeasured. A longer reserve or a supplied
alternative fuel could change the late response substantially.
This model clamps redox and phosphate availability and omits membrane
potential dynamics, glycolytic regulation and changes in substrate
preference. Predictions after severe depletion are illustrative.

## Sensor mapping

ATeam AT1.03 responds to MgATP. The mapping uses
R/Rmin = 1 + (D − 1) A^n/(Kd^n + A^n) and returns R(t)/R(0).
Imamura et al. (2009), https://doi.org/10.1073/pnas.0904764106 ,
report D ≈ 2.3, n = 2.1 and Kd = 3.3 mM at 37 °C.
Affinity changes about fivefold per 10 °C. The default Kd of
0.66 mM is a temperature-adjusted approximation, not an in-cell
matrix calibration at the imaging temperature. The model treats
total matrix ATP concentration as sensor-accessible MgATP.
The instrument-specific zero, dynamic range, pH and Mg binding
are unknown. Bounds vary Kd over 0.3–1.2 mM and D over 1.5–3.0.
The glucose sensor uses Kd = 0.7 mM and D = 1.5 for
FLII12Pglu-700μδ6, based on Takanaga et al. (2008),
https://doi.org/10.1016/j.bbamem.2007.11.015 . The glucose
dynamic-range sensitivity is 1.25–1.75. Its zero-glucose ratio is
positive. All normalized optical ratios therefore have a nonzero
floor. The bounds are scenario and sensor ranges, not confidence
intervals. Exposure and perfusion timing may shift the traces.

## Frozen forecast

`calibration/hela/frozen/energetics` contains the first freeze
and a separately named one-factor sensitivity. Times are measured
from an ideal instantaneous switch to zero external glucose.
`predictions.csv` includes the primary, jointly short and jointly
long scenarios. `bounds.csv` is the pointwise envelope over those
three scenarios and the stated optical parameter grid. The
`sensitivity_*` files vary individual assumptions, including
a uniform Q10 = 2 time scaling from 37 to 23 °C. This Q10 is
assumed, not measured. It scales all rates including demand and
does not change the frozen stock sizes. The high-pool alternative
and one-factor results are outside the original envelope.

The primary sensor peak is 1.00374 at 13.25 s on a 0.25 s grid.
The long-reserve joint scenario peaks at 1.16477 at 35.5 s.
The original forecast is deliberately preserved. No numerical
outcomes from Depaoli Fig. 2C–F were used. Search snippets disclosed
qualitative direction and automated visual descriptions as recorded
in `reserved.md`. This is an outcome-informed prospective
quantitative forecast, not a blind study.

To reproduce a fresh freeze in an empty output directory, run
`PYTHONPATH=src:. python -B -m calibration.hela.energetics --freeze`
and then `--freeze-sensitivity`. Existing frozen files are protected
against replacement by the script. The focused solver is BDF with
relative tolerance 1e-9, absolute tolerance 1e-11 fmol and maximum
step 2 s. No whole-cell simulation is run.

## Post-release local HK option

The original energy API and all frozen forecasts remain unchanged.
An optional rival represents a share of glucose phosphorylation supplied
locally by matrix ATP exchange. Depaoli et al. (2018), Fig. 2G–I,
report that HK1/2 knockdown reduces the mitochondrial ATP peak and
discuss OMM-associated HK interacting with VDAC. This supports examining
a local route, without identifying the fraction or proving direct
channeling. The paper also considers reverse HK, which this model omits.

Call `make_channel_energy_model(parameters=EnergyParameters(),
carbon=TwoStateParameters(), history="HG", matrix_hk_fraction=.25)`
once, with `matrix_hk_fraction` between 0 and 1. Use its `base.initial`
as the initial `EnergyState`. Evaluate
`channel_energy_fluxes(state, model, glucose_mM, surface_glut1_copies,
active_ldha_tetramers, oxygen_mM=None, residues_s=None)` and apply
`channel_energy_derivative(state, flux)` once. Units match the base API.
The `base` field of the returned flux holds ordinary fluxes, and
`matrix_hk_atp` is the local ATP use in fmol/cell/s. This use is moved
from cytosol to matrix with equal and opposite ATP/ADP changes. The
reference bulk ANT capacity is reduced to preserve the initial balance.
The local rate is bounded by matrix ATP availability. Keep a single owner
for the resulting ATP and ADP stocks and for translation demand.

The default fraction 0.25 applies only to this optional API. It is a
group-informed scenario, not a measured HK localization fraction.
Fig. 2I siControl peak ΔR/R0 is approximately 0.0484 ± 0.0068 SEM
and minimum −0.2791 ± 0.0077. The 0.25 scenario predicts a peak
of 0.0536 and a late ratio near 0.733. Fig. 2I siHK1/2 gives
0.0193 ± 0.0023 and −0.2559 ± 0.0141, but the model does not
represent the knockdown and cannot predict its effect from enzyme counts.
The control is siRNA-treated and differs from the selected Fig. 2E cell.

For the selected Fig. 2E trace, the same 0.25 scenario after a 57.1 s
glucose-only alignment has MAE 0.1719, peak at 77.6 s, and a peak
ratio of 1.0536. The 0.75 scenario gives MAE 0.0514, peak at 79.6 s
and ratio 1.2336. The observed peak is approximately 1.12 near
220 s. The zero-local-coupling scenario gives MAE 0.1893 with the same
alignment. The local route improves the direction of the response
and leaves timing unexplained. These post-release comparisons are
development results, not independent validation. The 57.1 s alignment
is fitted to the glucose trace through 110 s and absorbs unknown perfusion
transit and model mismatch. It is not a measured transport delay.

Run `PYTHONPATH=src:. python -B -m calibration.hela.energetics_revision`
to recreate `outputs/energetics/revision_*`. Fig. 2I values are graphical
readings with axis coordinates recorded in `depaoli_extraction.json` and
recreated by `digitize_depaoli.py` from the open PDF image. The model
compares the group peak and minimum to extrema of one nominal response.
Averages of individual extrema need not equal extrema of the mean trace.
The observed SEM does not include digitization or model uncertainty.
