'Human Complex Portal CPX-26473, complex-9606.tsv line 1855. Sodium/proton exchanger complex, NHE3-CHP2 variant. CHP2 O43745 x2, SLC9A3 P48764 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 35613257.'

# By paralogy, one CHP2 can occupy each of the two SLC9A3 chains. Assume rapid access of the
# free cofactor shared with NHE1. Exclude mixed occupancy during this interval.
# Use the same NHE3 precursor as CHP1. As in l01_nhe3_chp1, completed units enter the recycling
# reserve. Count two exchanger and two retained cofactor chains per delivered dimer. Later
# trafficking does not resolve partner identity.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.



from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_26462 import right as right
from runs.contributions.l01_nhe3_chp1 import precursor as left
from runs.contributions.l01_nhe3_chp1 import reserve
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-26473, complex-9606.tsv line 1855. Sodium/proton exchanger complex, NHE3-CHP2 variant. CHP2 O43745 x2, SLC9A3 P48764 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 35613257. Assumed independent kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    splitting = parameter(0.1 / T, nonnegative=True)
    allocate = cycle(rate=pairing * left * left / 2,
                     per_cycle=[spend(2, left), form(1, dimer)], publish_extent=True)
    separate = cycle(rate=splitting * dimer,
                     per_cycle=[spend(1, dimer), form(2, left)])
    on = parameter(0.8 / (U * T), nonnegative=True)
    off = parameter(0.15 / T, nonnegative=True)
    # Two equivalent vacancies at entry, two opportunities to leave at saturation.
    first = cycle(rate=2 * on * dimer * right,
                  per_cycle=[spend(1, dimer), spend(1, right), form(1, single)])
    empty = cycle(rate=off * single,
                  per_cycle=[spend(1, single), form(1, right), form(1, dimer)])
    second = cycle(rate=on * single * right,
                   per_cycle=[spend(1, single), spend(1, right), form(1, full)],
                   publish_extent=True)
    partial = cycle(rate=2 * off * full,
                    per_cycle=[spend(1, full), form(1, right), form(1, single)])
    reserve: Stock = reads_amount(U)
    delivery = parameter(0.25 / T, nonnegative=True)
    mature = cycle(rate=delivery * full,
                   per_cycle=[spend(1, full), form(2, reserve)], publish_extent=True)


dimer = cell.stock(cytosol, "cpx_26473_slc9a3_free_dimer", U)
single = cell.stock(cytosol, "cpx_26473_one_cofactor", U)
full = cell.stock(cytosol, "cpx_26473_two_cofactors", U)
route = Assembly(
    left=left, right=right, reserve=reserve, dimer=dimer,
    single=single, full=full,
).named("cpx_26473_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=dimer).named("cpx_26473_dimer_access"),
    Access(pool=single).named("cpx_26473_partial_access"),
    Access(pool=full).named("cpx_26473_full_access"),
)
start: dict[Stock, Quantity] = {
    dimer: 0 * U,
    single: 0 * U,
    full: 0 * U,
}
