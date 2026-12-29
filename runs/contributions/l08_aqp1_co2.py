"""Add the CO2 leg to the AQP1 tetramer, beside the Rh pathway.

R-HSA-1237042 has the AQP1 tetramer carry CO2 inward. l08_aqp1 owns the
channel and models its water pathway only, saying in its own note that
the other modes are omitted, and l08b_rhag_co2 already moves CO2 between
the same two pools through RhAG: cytosolic CO2 from l03_bbox1 and the
extracellular gas of l11_ca4. This module adds the second, Rh-independent
route the event records, on the pores l08_aqp1 declares.

Opposing changes. The extracellular gas pool falls as the cytosolic one
rises, or the reverse, since the leg is symmetric and the net direction
is left to the gradient. What uses the delivered cargo: carbonic
anhydrase hydration on each side, CA4 outside and the cytosolic enzyme
behind the bicarbonate pools, and the decarboxylation inputs that feed
cytosolic CO2; the same carbon balance l08b_rhag_co2 states, now with
two parallel channels in it. Adding AQP1 pores therefore shortens the
time to equilibrium without moving the equilibrium, the same way
l08_aqp1 describes for water.

How firm this is. The event's reference PMID 9486145 (Nakhoul, Davis,
Romero and Boron, Am J Physiol 1998) reports that AQP1 expression
raises oocyte CO2 permeability by roughly a third to a half, and
Cooper and Boron reached the same conclusion with the same system. It
is also contested for the red cell: CO2 transport was reported to be
unchanged in AQP1-null human and mouse erythrocytes (Yang, Fukuda, van
Hoek, Matthay, Ma and Verkman, J Biol Chem 275:2686, 2000), which is
why the coefficient below is deliberately modest and replaceable, and
why setting it to zero recovers the cell as it was. No physiological
claim is made for the size of this route; only the event's direction is
taken.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas as inside
from runs.contributions.l08_aqp1 import channels
from runs.contributions.l11_ca4 import gas as outside


class PoreCarbonDioxide(Component):
    source = (
        "P29972, R-HSA-1237042, passive and symmetric down the gradient, "
        "in the dilute form l08b_rhag_co2 uses. Assume 0.1/(U T) per pore "
        "U: PMID 9486145 measured a whole-oocyte increase at unknown "
        "channel density, so only a modest additive contribution is taken "
        "and no per-pore rate is derived from it. The figure is not "
        "comparable with the 0.3/(U T) of RhAG, because l08_aqp1 counts "
        "four water pores per tetramer while l08_rhag counts whole "
        "channels. No block is applied: PMID 17712059, the paper behind "
        "the amine block on the Rh route, reports the Rh-independent CO2 "
        "pathway as not inhibitable, so an amine term here would "
        "contradict its own source. Equal effective volumes, no "
        "counter-ion, no charge and no hydration inside the pore. The "
        "channel is read and retained."
    )
    pores: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    entry = flow(source=bath, target=free, rate=permeability * pores * bath, publish_total=True)
    exit_cell = flow(source=free, target=bath, rate=permeability * pores * free,
                     publish_total=True)


# No new stock: both CO2 pools and the pore count are declared by their
# owners, so this file declares nothing and sets no starting amount. The
# pore pool is only read here, not spent, so it needs no policy; the
# water access policies of l08_aqp1 are untouched.
parts: tuple[Component, ...] = (
    PoreCarbonDioxide(pores=channels, bath=outside, free=inside).named("l08_aqp1_co2_passage"),
)
# Illustrative comparison, not a prediction: with the surface AQP1 pulse
# of l08_aqp1 and matched carbonic anhydrase, load one CO2 pool and
# compare approach to equilibrium with RhAG alone, with AQP1 alone and
# with both; carbon is conserved across both gas pools, both bicarbonate
# pools and the decarboxylation inputs, as l08b_rhag_co2 states.
# Implemented without execution; no run has exercised this.
start: dict[Stock, Quantity] = {}
