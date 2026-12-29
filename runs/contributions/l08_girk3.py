"""Q92806 RHEA:29463. PMID 10956667 supports brain GIRK2/3
coassembly and about fivefold lower G beta gamma sensitivity than
GIRK1-containing channels in CHO cells. Assume a 2:2 configuration
and apply that ratio to the shared 1 U signal scale as a proxy.
It was not measured against the modeled GIRK2 homomer.

Compare GIRK2 homomer delivery and pump-facing K release with varied
GIRK3 at fixed free partner input. Count one of each chain per mixed
pair and two of each per downstream particle, with no turnover over
the pulse. Outward movement conserves potassium across the membrane.
"""

from cellmodel import Component, Quantity, Stock, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_girk2 import GIRK2Pulse, chain, partner, pip2, potassium_in, potassium_out, sodium_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GirkTwoThree(GIRK2Pulse):
    source = (
        "Borrow GIRK2 encounter, delivery, rapid nondepleting Na and "
        "PIP2 gating and imposed outward drive. Permit two shared "
        "GIRK2 pools per T at unit folded chain inputs."
    )
    three: Stock = reads_amount(U)
    half = parameter(5 * U, within=(0.001, 1000))
    _signal = GIRK2Pulse._signal
    _gate = _signal * _signal / (_signal * _signal + half * half) * GIRK2Pulse.lipid / (GIRK2Pulse.lipid + 1 * U)
    pair = cycle(rate=GIRK2Pulse.association * GIRK2Pulse.chain * three,
                 per_cycle=[spend(1, GIRK2Pulse.chain), spend(1, three), form(1, GIRK2Pulse.dimer)])
    activate = flow(source=GIRK2Pulse.closed, target=GIRK2Pulse.opened,
                    rate=GIRK2Pulse.activation * GIRK2Pulse.closed * _gate)


three = cell.stock(cytosol, "girk3_chain", U)
dimer, transit, closed, opened = (
    cell.stock(cytosol, "girk23_" + state, U) for state in ("dimer", "transit", "closed", "open")
)
route = GirkTwoThree(chain=chain, three=three, dimer=dimer, transit=transit, closed=closed,
                     opened=opened, signal=partner, lipid=pip2, sodium=sodium_in,
                     inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route, Access(pool=chain).named("girk2_chain_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (three, dimer, transit, closed, opened)}
