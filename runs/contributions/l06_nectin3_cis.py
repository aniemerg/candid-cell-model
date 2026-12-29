"""At fixed opposed nectin-1 compare delivery of afadin-binding tails.
Count two surface nectin-3 per cis pair. Upon trans engagement lose
lateral identity and return the second unengaged chain to surface.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_nectin3 import surface, opposed, tail
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NectinLateral(Component):
    source = (
        "R-HSA-433711, PMID 10744716 nectin-3alpha cis homodimers "
        "and trans recognition of nectin-1. Use the pre-existing "
        "monomer route in parallel. Assume one arm accessible per "
        "pair with rapid dispersion on first trans contact. Borrow "
        "CDH1 0.3/(U T) pairing, 0.3/T release and nectin 1/(U T) "
        "encounter per accessible arm. No calcium cost."
    )
    mobile: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    opposite: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    pair = parameter(0.3 / (U*T), nonnegative=True)
    off = parameter(0.3 / T, nonnegative=True)
    bind = parameter(1 / (U*T), nonnegative=True)
    join = cycle(rate=pair * mobile * mobile, per_cycle=[spend(2, mobile), form(1, paired)])
    separate = cycle(rate=off * paired, per_cycle=[spend(1, paired), form(2, mobile)])
    engage = cycle(rate=bind * paired * opposite,
                   per_cycle=[move(1, paired, contact), spend(1, opposite), form(1, mobile)], publish_extent=True)


paired = cell.stock(cytosol, "cis_nectin3_pair", U)
parts: tuple[Component, ...] = (
    Access(pool=surface).named("nectin3_surface_access"),
    Access(pool=opposed).named("opposed_nectin1_access"),
    Access(pool=paired).named("nectin3_cis_access"),
    NectinLateral(mobile=surface, paired=paired, opposite=opposed, contact=tail),
)
start: dict[Stock, Quantity] = {paired: 0 * U}
