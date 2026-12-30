'Human Complex Portal CPX-26469, complex-9606.tsv line 1851. Sodium/proton exchanger complex, NHE2-CHP1 variant. CHP1 Q99653 x2, SLC9A2 Q9UBY0 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 17050540, 34108458.'

# By paralogy, one CHP1 can occupy each of the two SLC9A2 chains. Assume rapid access of the
# free cofactor shared with NHE1. Exclude mixed occupancy during this interval.
# Use a supplemental epithelial NHE2 surface cohort, indexed on the same sodium and proton
# pools as l08_nhe1. The unoccupied chain supply includes maturation and surface arrival.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Borrow 0.09/T per unoccupied site from l12b_nhe1_chp1 and 0.9/T per associated site from
# l08_nhe1. The unoccupied dimer has one transport owner. Each exchange moves one sodium and
# one proton oppositely, without an explicit ATP hydrolysis step.
# Assume one occupied and one basal site contribute at partial occupancy.
# Free SLC9A2 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_nhe1 as nhe
from runs.contributions.l09_turnover import Access
from runs.contributions.l12b_nhe1_chp1 import cofactor as right
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-26469, complex-9606.tsv line 1851. Sodium/proton exchanger complex, NHE2-CHP1 variant. CHP1 Q99653 x2, SLC9A2 Q9UBY0 x2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 17050540, 34108458. Assumed sites kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    splitting = parameter(0.1 / T, nonnegative=True)
    allocate = cycle(rate=pairing * left * left / 2,
                     per_cycle=[spend(2, left), form(1, dimer)], publish_extent=True)
    separate = cycle(rate=splitting * dimer,
                     per_cycle=[spend(1, dimer), form(2, left)])
    on = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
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


left = cell.stock(cytosol, "free_slc9a2", U)
dimer = cell.stock(cytosol, "cpx_26469_slc9a2_free_dimer", U)
single = cell.stock(cytosol, "cpx_26469_one_cofactor", U)
full = cell.stock(cytosol, "cpx_26469_two_cofactors", U)
route = Assembly(
    left=left, right=right, dimer=dimer, single=single,
    full=full,
).named("cpx_26469_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=dimer).named("cpx_26469_dimer_access"),
    Access(pool=single).named("cpx_26469_partial_access"),
    nhe.SurfaceExchange(carrier=single, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=0.99 / T)
        .named("cpx_26469_single_exchange"),
    nhe.SurfaceExchange(carrier=full, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=1.8 / T)
        .named("cpx_26469_full_exchange"),
    nhe.SurfaceExchange(carrier=dimer, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=0.18 / T)
        .named("cpx_26469_dimer_exchange"),
    Access(pool=left).named("cpx_26469_free_chain_access"),
    synthesis(left, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(left, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    left: 0.5 * U,
    dimer: 0 * U,
    single: 0 * U,
    full: 0 * U,
}
