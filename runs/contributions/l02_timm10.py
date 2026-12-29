"""P62072. Is oxidized TIMM10 available for new carrier slots?

PMID 14726512 and PMC9041937 motivate a soluble TIMM9:TIMM10
hexamer distinct from membrane TIMM10B-containing machinery.
Use the alternating 3:3 organization as a human approximation and
one effective client slot per hexamer as in l03_timm9. IMS stocks
indexed by matrix. Follow final thiol-pair oxidation only as in
l02_gfer. Supply mature TIMM9 separately from that module's complete
partner sets. No baseline duplication of existing TIM9/10 capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l03_timm9 import slots
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SmallTimAssembly(Component):
    source = (
        "Borrow TIMM9 unit MIA40 exchange and client capture scales. "
        "Count available pairs as bookkeeping units without asserting "
        "a stable dimer intermediate. Group three pairs per ring, "
        "assuming 1 U/T ring formation at 3 U pairs."
    )
    incoming: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter((1 / 27) / (U * U * T), nonnegative=True)
    fold = cycle(rate=exchange * incoming * ox, per_cycle=[move(1, incoming, ten), move(1, ox, red)])
    pair = cycle(rate=association * ten * nine, per_cycle=[move(1, ten, paired), spend(1, nine)])
    complete = cycle(rate=assembly * paired * paired * paired,
                     per_cycle=[spend(3, paired), form(1, slot)], publish_extent=True)


incoming, ten, nine, paired = states = tuple(
    cell.stock(matrix, "ims_" + name, U)
    for name in ("timm10_last_pair", "mature_timm10", "mature_timm9", "timm9_timm10_pair_units")
)
parts: tuple[Component, ...] = (
    SmallTimAssembly(incoming=incoming, ox=oxidized, red=reduced, ten=ten, nine=nine,
                     paired=paired, slot=slots),
    # l03_timm10b also draws pair units and mature TIMM10 for the resident
    # TIM9-TIM10-TIM10B hexamer. Proportional split under two turnovers per T.
    Access(pool=paired).named("timm9_timm10_pair_access"),
    Access(pool=ten).named("mature_timm10_access"),
)
# Compare SLC25A20 delivery and COX17 oxidation across TIMM10 pulses.
# Incoming + ten + paired + 3 completed rings conserves tracer TIMM10.
# Each completed ring joins free slots and is returned on TIM22 handoff.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
