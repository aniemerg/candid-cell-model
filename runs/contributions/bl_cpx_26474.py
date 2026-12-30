'Human Complex Portal CPX-26474, complex-9606.tsv line 1856. Sodium/proton exchanger complex, NHE3-CHP3 variant. SLC9A3 P48764 x2, TESC Q96BS2 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 35613257.'

# By paralogy, one TESC can occupy each of the two SLC9A3 chains. Assume rapid access of the
# free cofactor shared with NHE1. Exclude mixed occupancy during this interval.
# Use the same NHE3 precursor as CHP1. As in l01_nhe3_chp1, completed units enter the recycling
# reserve. Count two exchanger and two retained cofactor chains per delivered dimer. Later
# trafficking does not resolve partner identity.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.



from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_26464 import right as right
from runs.contributions.bl_cpx_26473 import dimer as left
from runs.contributions.l01_nhe3_chp1 import reserve
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-26474, complex-9606.tsv line 1856. Sodium/proton exchanger complex, NHE3-CHP3 variant. SLC9A3 P48764 x2, TESC Q96BS2 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 35613257. Assumed independent kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    on = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.05 / T, nonnegative=True)
    # Two equivalent vacancies at entry, two opportunities to leave at saturation.
    first = cycle(rate=2 * on * left * right,
                  per_cycle=[spend(1, left), spend(1, right), form(1, single)])
    empty = cycle(rate=off * single,
                  per_cycle=[spend(1, single), form(1, right), form(1, left)])
    second = cycle(rate=on * single * right,
                   per_cycle=[spend(1, single), spend(1, right), form(1, full)],
                   publish_extent=True)
    partial = cycle(rate=2 * off * full,
                    per_cycle=[spend(1, full), form(1, right), form(1, single)])
    reserve: Stock = reads_amount(U)
    delivery = parameter(0.1 / T, nonnegative=True)
    mature = cycle(rate=delivery * full,
                   per_cycle=[spend(1, full), form(2, reserve)], publish_extent=True)


single = cell.stock(cytosol, "cpx_26474_one_cofactor", U)
full = cell.stock(cytosol, "cpx_26474_two_cofactors", U)
route = Assembly(
    left=left, right=right, reserve=reserve, single=single,
    full=full,
).named("cpx_26474_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=single).named("cpx_26474_partial_access"),
    Access(pool=full).named("cpx_26474_full_access"),
)
start: dict[Stock, Quantity] = {
    single: 0 * U,
    full: 0 * U,
}
