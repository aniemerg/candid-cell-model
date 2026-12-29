"""O14958. PMID 14871888, purified cardiac calsequestrin capacity
about 60 calcium ions per molecule with increased binding during
oligomerization. Represent that capacity as 30 effective two-ion
units per CASQ2 equivalent. These pairs are a coarse description of
cooperativity, not an assignment of molecular site geometry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_serca import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CardiacBuffer(Component):
    source = (
        "Borrow HRC dissociation 2/T. Assume the second association "
        "is twice as fast as the first at equal SR calcium. Choose "
        "one and two per T at unit calcium, without concentration "
        "calibration. Assume no CASQ2 turnover over one discharge. "
        "Use the existing l02_hrc store allocation."
    )
    calcium: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(2 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=first * vacant * calcium,
                 per_cycle=[move(1, vacant, single), spend(1, calcium)])
    fill = cycle(rate=second * single * calcium,
                 per_cycle=[move(1, single, double), spend(1, calcium)])
    empty = cycle(rate=off * double,
                  per_cycle=[move(1, double, single), form(1, calcium)], publish_extent=True)
    release = cycle(rate=off * single,
                    per_cycle=[move(1, single, vacant), form(1, calcium)])


vacant, single, double = (
    cell.stock(cytosol, "sr_casq2_site_pair_" + name, U) for name in ("empty", "one", "two")
)
parts: tuple[Component, ...] = (
    Access(pool=single).named("casq2_single_access"),
    CardiacBuffer(calcium=stored, vacant=vacant, single=single, double=double),
)
# Move calcium from the initial SR pulse into single + 2*double for
# preloaded scenarios. Compare RyR2 release and recovery with fixed
# total calcium. Vacant + single + double counts all pair units.
start: dict[Stock, Quantity] = {vacant: 0 * U, single: 0 * U, double: 0 * U}
