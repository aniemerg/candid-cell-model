'Human Complex Portal CPX-26471, complex-9606.tsv line 1853. Sodium/proton exchanger complex, NHE2-CHP3 variant. TESC Q96BS2 x2, SLC9A2 Q9UBY0 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 17050540, 34108458.'

# By paralogy, one TESC can occupy each of the two SLC9A2 chains. Assume rapid access of the
# free cofactor shared with NHE1. Exclude mixed occupancy during this interval.
# Use a supplemental epithelial NHE2 surface cohort, indexed on the same sodium and proton
# pools as l08_nhe1. The unoccupied chain supply includes maturation and surface arrival.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Borrow 0.09/T per unoccupied site from l12b_nhe1_chp1 and 0.9/T per associated site from
# l08_nhe1. The unoccupied dimer has one transport owner. Each exchange moves one sodium and
# one proton oppositely, without an explicit ATP hydrolysis step.
# Assume one occupied and one basal site contribute at partial occupancy.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_nhe1 as nhe
from runs.contributions.bl_cpx_26464 import right as right
from runs.contributions.bl_cpx_26469 import dimer as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-26471, complex-9606.tsv line 1853. Sodium/proton exchanger complex, NHE2-CHP3 variant. TESC Q96BS2 x2, SLC9A2 Q9UBY0 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 17050540, 34108458. Assumed sites kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    on = parameter(0.12 / (U * T), nonnegative=True)
    off = parameter(0.06 / T, nonnegative=True)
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


single = cell.stock(cytosol, "cpx_26471_one_cofactor", U)
full = cell.stock(cytosol, "cpx_26471_two_cofactors", U)
route = Assembly(
    left=left, right=right, single=single, full=full,
).named("cpx_26471_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=single).named("cpx_26471_partial_access"),
    nhe.SurfaceExchange(carrier=single, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=0.99 / T)
        .named("cpx_26471_single_exchange"),
    nhe.SurfaceExchange(carrier=full, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=1.8 / T)
        .named("cpx_26471_full_exchange"),
)
start: dict[Stock, Quantity] = {
    single: 0 * U,
    full: 0 * U,
}
