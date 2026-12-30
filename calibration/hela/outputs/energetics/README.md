# Glucose-switch forecast

The numerical forecasts are in `calibration/hela/frozen/energetics`.
They were generated before reading the reserved numerical panels.
The source search did expose qualitative direction and an automated
description of an adjacent panel, as documented in
`calibration/hela/data/adenylates/reserved.md`.

The primary forecast has a matrix ATeam ratio peak of 1.00374
at 13.25 s after an ideal 10-to-0 mM switch. The jointly short
scenario peaks at 1.00019 at 2.25 s. The jointly long scenario peaks
at 1.16477 at 35.5 s. These are model-derived extrema on a 0.25 s
grid. The 600 s primary ratio is 0.73267. The separate one-factor
forecast identifies the assumed glycolytic delay as especially
influential for peak size. The Arai-scale pool changes the optical
response considerably. Temperature scaling changes the timing.

The original pointwise bounds cover only the three joint scenarios
and the sensor parameter grid. They are not statistical confidence
intervals or bounds on every possible model. The one-factor files
are additional forecasts and are outside those original bounds.
Late severe depletion is an illustrative consequence of fixed
demand regulation and finite assumed fuel.

The reference oxygen consumption and adenylate pools come from
different studies. Exchange, compartment volumes, intermediate
delay and reserve size are effective assumptions. The detailed
equations, units and source limitations are in
`calibration/hela/data/adenylates/energetics.md`.
