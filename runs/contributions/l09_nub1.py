"""Q9Y5A7. PMID 11585840 supports NUB1 association with NEDD8
and proteasomal targeting. Test the free-modifier interpretation
only. No capture of activated NEDD8 or intact cullins. Assume rapid
nuclear equilibration of the small free pool supplied by SENP8.
Compare UBA3 recharging and nuclear DAXX disposal as NUB1 varies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_senp8 import mature
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


class NubDelivery(Component):
    source = (
        "Assume one modifier per shuttle. Borrow 1 T binding at "
        "unit shuttle and 2 T escape. Model rapid release of NUB1 "
        "on proteasome engagement with 0.5/(U T) ERAD encounter "
        "scale. Keep proteasomal energy costs implicit."
    )
    shuttle: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * shuttle * modifier,
                 per_cycle=[move(1, shuttle, held), spend(1, modifier)])
    detach = cycle(rate=escape * held,
                   per_cycle=[move(1, held, shuttle), form(1, modifier)])
    deliver = cycle(rate=encounter * held * slot,
                    per_cycle=[move(1, held, shuttle), move(1, slot, busy)], publish_extent=True)


shuttle, held, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "available_nub1", "nub1_nedd8", "proteasome_nedd8", "nedd8_peptide_units",
    )
)
# Held, busy and products retain one modifier equivalent each.
# Held also sequesters NUB1 and busy occupies one nuclear slot.
parts: tuple[Component, ...] = (
    NubDelivery(shuttle=shuttle, modifier=mature, held=held, slot=nuclear_slots, busy=busy),
    Access(pool=held).named("nub1_nedd8_access"),
    Access(pool=mature).named("mobile_nedd8_access"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_nedd8"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (shuttle, held, busy, products)}
