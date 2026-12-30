# Carbon calibration

The primary forecast is the shared Michaelis law in `runs/hela/carbon.py`.
It is a coarse net entry law calibrated to Mulukutla 2014 Fig. 3A, with
nominal glucose doses and both histories held out together at each dose.
See `../../data/energy/README.md` for source context and graph limitations.
The data are 0–6 h exchange slopes, not direct instantaneous enzyme rates.

## Model choices

The shared law has two fitted parameters. It wins the primary grouped
cross-validation comparison among the Michaelis and Hill alternatives.
It cannot represent the large difference between histories at intermediate
glucose. History-specific Michaelis and Hill laws use separate apparent
midpoints with a shared maximum. The source describes feedback and
feed-forward regulation in glycolysis, but does not identify transition
rates or a GLUT1-specific mechanism for the observed flux states.
The history labels condition the rate on the initial culture history.
They do not evolve or predict hysteresis under arbitrary glucose changes.

The exploratory two-state model combines a basal saturating response with
a history-dependent activated fraction. It uses fixed Hill exponents 2
and 4 as assumptions. This bounded mixture has five fitted parameters.
Its smaller training error and similar grouped prediction error at exponent
4 warrant future data on state transitions. It remains an exploratory
sensitivity because the activation exponent, state occupancy, and timescale
are not independently measured. The additional parameterization is not the
primary forecast. The fixed-state models do not establish dynamical bistability.

The primary grouped RMSE is 73.15 nmol per million cells per hour for the
shared Michaelis model, 79.20 for history Michaelis, and 85.45 for history
Hill. The held 25 mM dose has errors of 5.24, 123.91, and 129.30 respectively.
Excluding that dose only from the scoring aggregate gives 81.74, 63.26, and
70.34. The fold itself remains trained without that dose. Graph-derived
concentration positions give a separate sensitivity in the comparison CSV.
Neither scoring convention establishes molecular kinetic constants.

## Finite culture volume

The methods specify 2 million cells/mL, 1 mL medium and samples at 0, 2, 4,
6 h, with linear regression. At a nominal 2 mM, a constant 270 nmol per
million cells per hour would consume 3.24 mM in 6 h. That exceeds the
initial medium glucose. The regression slope need not equal the endpoint
average, but its magnitude also has a bound. For concentrations between 0
and initial G0, the four-point OLS slope cannot exceed 0.2 G0 mM/h in
magnitude. At the stated density this corresponds to 100 G0 nmol per
million cells per hour, or 200 at nominal 2 mM. The graphical estimate is
about 270. At the plotted x position of 2.32 mM, the bound is about 232.
Other violations and hypothetical densities are listed in
`finite_volume_bounds.csv`. These bounds assume the x coordinate is
initial concentration, no glucose replenishment, fixed cell density, and
the stated common sampling schedule. A different denominator, actual
starting concentration or sampling convention could change the result.
The article does not provide the underlying concentration traces here.

The separate finite-volume sensitivity fits the OLS slope of a closed
culture with dG/dt = -0.002 q(G) at 2 million cells/mL, with fixed cell
number and history. It cannot reconcile data beyond the bound. A 1 or 4
million cells/mL case is hypothetical. The fitted parameter values and
forecast files are separate from the primary forecast.

## Flux accounting and transfer

Flux units in the runtime law are nmol per million cells per hour. One
such unit equals 167281.69 molecules per cell per second. The reference
100,000 surface GLUT1 copies and 1,000,000 active LDHA tetramers are
assumptions for scaling, not measured active amounts. For context the
abundance calibration estimates whole-cell chains, including inaccessible
and unassembled material. The fitted maximal uptake absorbs other
transporters, downstream demand, and intracellular backpressure. Scaling
by active GLUT1 is an explicit extrapolation. The LDHA ceiling is set to
1.25 times twice the fitted maximum glucose uptake at the reference
abundance. This is an assumed spare capacity, not an identified kcat.
The cap matters only when active LDHA is reduced or uptake rises.

Del Dotto 2025 Fig. 1 gives approximate 24 h amounts of 5.4 µmol glucose
consumed and 10.1 µmol lactate released per million HeLa cells. The
transferred lactate carbon fraction is 10.1/(2×5.4). It is not a tracer
measurement and can vary across media or histories. The law caps lactate at
2 times glucose uptake and at the assumed LDHA capacity. The returned
unassigned glucose is carbon not assigned to lactate, in glucose
equivalents. The returned ATP is only the net glycolytic ATP associated
with lactate formed from glucose, one ATP per lactate. ATP production
from unassigned carbon is unknown. No ATP stock is created. Lactate uptake,
other carbon sources, intracellular glucose dynamics and explicit redox
balance are outside this effective law.

## Frozen predictions

`fig3b_forecast.csv` is the primary unconditional forecast.
`fig3b_all_forecasts.csv` contains the three main alternatives.
`fig3b_conditional_forecast.csv` uses observed Fig. 3A uptake multiplied by
the independent carbon yield, so its error isolates yield transfer more
closely. The finite-volume and two-state files contain separate
sensitivities. All forecasts precede viewing Fig. 3B values. The normal
calibration command writes the main forecasts, while `--finite-volume`
and `--two-state` write only their respective sensitivity files. Preserve
these files before scoring the reserved panel.
