"""P48051 GIRK2 (KCNJ6) and P48544 GIRK4 (KCNJ5). Vary GIRK2 chains at
fixed GIRK1 and GIRK4 and compare atrial-type GIRK1:GIRK4 channel
delivery, GIRK2 homomer delivery and the potassium released toward
the Na/K pump. The state that matters is the mixed GIRK2:GIRK4 pair.
It takes one chain from each productive route and returns a channel
that passes little current, so the Na/K pump sees less potassium
substrate than the same chains would have given it.

PMID 9245502 (Wischmeyer 1997, Mol Cell Neurosci 9:194, Xenopus
oocytes): combinations of Kir3.2, Kir3.3 and Kir3.4 formed functional
channels ineffectively, and each gave prominent currents only with
Kir3.1. PMID 10659995 (Schoots 1999, Cell Signal 11:871, human
subunits in oocytes): the largest currents came from Kir3.2c alone
and Kir3.1 with Kir3.2c, then Kir3.1 with Kir3.4, with selective
formation of some combinations. PMID 7592809 (Ferrer 1995, J Biol
Chem 270:26086): human islet cells express these subunits together.
Demonstrated: the subunits meet in one cell and the mixed pair gives
small currents. Assumed: that the mixed pair assembles and reaches
the surface at the GIRK2 rates and that its small current is a
tenfold lower passage, an illustrative proxy that does not separate
surface delivery from open probability. G beta gamma sensitivity is
left at the GIRK2 homomer scale because no ratio was measured.

Count one of each chain per mixed pair and two of each per
downstream particle, no turnover over the pulse, as in l08_girk3.
Outward movement conserves potassium across the membrane.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_girk2 import chain, partner, pip2, potassium_in, potassium_out, sodium_in
from runs.contributions.l05_girk import girk4
from runs.contributions.l08_girk3 import GirkTwoThree
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GirkTwoFour(GirkTwoThree):
    source = (
        "Reuse the l08_girk3 mixed-pair route with GIRK4 in the "
        "place of GIRK3: GIRK2 encounter, delivery, nondepleting "
        "Na and PIP2 gating and the imposed outward drive. The two "
        "changed values are set at the call below: the G beta gamma "
        "half scale back at 1 U, and passage at 0.01/(U T), one "
        "tenth of the GIRK2 value, for the small currents of PMID "
        "9245502. Both are assumptions."
    )


# Owned here: the mixed pair and its downstream particles. GIRK2
# chains keep their owner and policy (girk2_chain_access in
# l08_girk3). GIRK4 chains keep their owner. They gained a second
# user here, so their one policy was added in l05_girk.
dimer, transit, closed, opened = states = tuple(
    cell.stock(cytosol, "girk24_" + state, U) for state in ("dimer", "transit", "closed", "open")
)
parts: tuple[Component, ...] = (
    GirkTwoFour(chain=chain, three=girk4, dimer=dimer, transit=transit, closed=closed,
                opened=opened, signal=partner, lipid=pip2, sodium=sodium_in,
                inside=potassium_in, outside=potassium_out,
                half=1 * U, passage=0.01 / (U * T)).named("l01_girk2_girk4_route"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
