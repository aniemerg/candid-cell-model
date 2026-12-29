"""Q92968. doi:10.1038/s41467-024-47605-w supports contact
of human PEX13 with the PEX14 N-terminal domain and a role in
import. Count one effective contact per l09_pex12 docking unit.
Do not infer full pore stoichiometry or a direct catalytic effect.

Compare ACOT4 arrival and ACAA1 access at equal PEX14 and RING
channel supply across PEX13 pulses. Hold preassembled sites fixed
initially. Track both partners in free docking pairs, completed
sites, cargo-occupied sites and sequestered sites. Pair dissociation
returns unpaired partners only before RING engagement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_pex12 import dock
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeroxisomalDockingPair(Component):
    source = (
        "Assume membrane-inserted partners remain stable during the "
        "assembly pulse. Borrow l09_pex12 1 T unit-input pairing and "
        "2 T residence before commitment. Effective surface encounters "
        "are not calibrated from isolated domain binding."
    )
    organizer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=capture * organizer * partner,
                 per_cycle=[move(1, organizer, pair), spend(1, partner)], publish_extent=True)
    split = cycle(rate=release * pair,
                  per_cycle=[move(1, pair, organizer), form(1, partner)], publish_extent=True)


pex13 = cell.stock(cytosol, "peroxisomal_free_pex13", U)
pex14 = cell.stock(cytosol, "peroxisomal_free_pex14", U)
parts: tuple[Component, ...] = (
    PeroxisomalDockingPair(organizer=pex13, partner=pex14, pair=dock),
    Access(pool=dock).named("pex13_14_pair_access"),
)
start: dict[Stock, Quantity] = {pex13: 0 * U, pex14: 0 * U}
