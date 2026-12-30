'Human Complex Portal CPX-26464, complex-9606.tsv line 1847. Sodium/proton exchanger complex, NHE1-CHP3 variant. SLC9A1 P19634 x2, TESC Q96BS2 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23506868, 30287853.'

# One TESC, also called CHP3, can occupy each end of an existing NHE1 surface dimer. Count two
# NHE1 chains per dimer from its initial allocation through both occupancy states.
# Both CHP2 and TESC recruit the same vacant dimer. Hold each singly occupied dimer for another
# TESC or release. Mixed occupancy and regulatory marks are unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Borrow 0.09/T per unoccupied site from l12b_nhe1_chp1 and 0.9/T per associated site from
# l08_nhe1. The unoccupied dimer has one transport owner. Each exchange moves one sodium and
# one proton oppositely, without an explicit ATP hydrolysis step.
# Assume one occupied and one basal site contribute at partial occupancy.
# Free TESC starts at 0.2 U. Its assumed 0.02/T loss gives a free mean lifetime of 50 T. Supply
# combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_nhe1 as nhe
from runs.contributions.bl_cpx_26462 import dimer as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-26464, complex-9606.tsv line 1847. Sodium/proton exchanger complex, NHE1-CHP3 variant. SLC9A1 P19634 x2, TESC Q96BS2 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23506868, 30287853. Assumed sites kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    on = parameter(0.2 / (U * T), nonnegative=True)
    off = parameter(0.08 / T, nonnegative=True)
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


right = cell.stock(cytosol, "free_tesc", U)
single = cell.stock(cytosol, "cpx_26464_one_cofactor", U)
full = cell.stock(cytosol, "cpx_26464_two_cofactors", U)
route = Assembly(
    left=left, right=right, single=single, full=full,
).named("cpx_26464_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=single).named("cpx_26464_partial_access"),
    nhe.SurfaceExchange(carrier=single, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=0.99 / T)
        .named("cpx_26464_single_exchange"),
    nhe.SurfaceExchange(carrier=full, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=1.8 / T)
        .named("cpx_26464_full_exchange"),
    Access(pool=right).named("cpx_26464_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.02 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
    single: 0 * U,
    full: 0 * U,
}
