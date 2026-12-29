"""Q6ZMT1 STAC2 holds open CaV1.2 and prolongs calcium entry.

PMID 25548159 (Polster 2015, tsA201 cells): Stac3 binds CaV1.2 and
greatly slows current inactivation, with Stac2 acting similarly.
Neither is needed for CaV1.2 surface expression. PMID 29078335
(Wong King Yuen 2017): the STAC2 tandem SH3 domains bind the II-III
linker of CaV1.1 and CaV1.2, with a crystal structure of the complex.

The cargo is calcium. It enters the cytosol from the external
aliquot through STAC2-held open channels and leaves by the existing
pumps and buffers. One STAC2 sits on one conducting CaV1.2 from
l12_cav12. Held channels conduct as before but inactivate slowly,
and STAC2 returns to the free pool when its channel inactivates or
lets go. The existing dyad trigger and every calcium reader see
the extra entry. Free STAC2 falls while channels are held.

STAC2 is neuronal, so held channels are given no RyR2 coupling of
their own. UniProt's redundant role in CaV1.1 surface expression
rests on Stac3 in the cited work and is not coded for STAC2. That
is unresolved, not zero.

Compare cumulative entry and cytosolic calcium at equal conducting
CaV1.2 with and without STAC2. Total CaV1.2 adds the held state.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cav12 import bath, calcium, conducting, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Stac2Hold(Component):
    source = (
        "PMID 25548159 and 29078335. Direction measured, no rate "
        "transferred. Borrow the l12_cav12 permeability 1/(U T) and its "
        "1/T closure as the unheld reference. Assume tenfold slower "
        "closure while held for 'greatly slows', 1/(U T) binding to the "
        "open channel and 2 T residence. Binding to closed channels is "
        "not resolved because l12_cav12 starts from the open cohort."
    )
    regulator: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    closure = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=binding * regulator * opened,
                 per_cycle=[move(1, opened, held), spend(1, regulator)], publish_extent=True)
    unbind = cycle(rate=departure * held,
                   per_cycle=[move(1, held, opened), form(1, regulator)])
    enter = flow(source=outside, target=inside, rate=permeability * held * outside,
                 publish_total=True)
    close = cycle(rate=closure * held,
                  per_cycle=[move(1, held, closed), form(1, regulator)], publish_extent=True)


free = cell.stock(cytosol, "free_stac2", U)
held = cell.stock(cytosol, "stac2_cav12_open", U)
parts: tuple[Component, ...] = (
    Stac2Hold(regulator=free, opened=conducting, held=held, closed=inactive,
              outside=bath, inside=calcium).named("l08_stac2_cav12_hold"),
    Access(pool=free).named("l08_stac2_access"),
    # No STAC2 translation is modeled. The neuronal cohort is an
    # explicit input with zero default.
    synthesis(free, 0 * U / T, source="Optional neuronal STAC2 cohort. Zero is a default."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime. Channel-held STAC2 is protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
