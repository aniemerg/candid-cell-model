'Human Complex Portal CPX-26462, complex-9606.tsv line 1845. Sodium/proton exchanger complex, NHE1-CHP2 variant. CHP2 O43745 x2, SLC9A1 P19634 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 16710297, 31912575.'

# Two existing CHP-free NHE1 surface sites reversibly allocate one dimer. This counts chain
# equivalents without assuming the original single-site quantity was a physical monomer. The
# entry places a CHP2 molecule at each end of an NHE1 dimer.
# The same surface sites can associate with CHP1. Commit either two CHP2 or two TESC partners
# to a full dimer. Mixed occupancy and associated regulatory marks are unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Borrow 0.09/T per unoccupied site from l12b_nhe1_chp1 and 0.9/T per associated site from
# l08_nhe1. The unoccupied dimer has one transport owner. Each exchange moves one sodium and
# one proton oppositely, without an explicit ATP hydrolysis step.
# Assume one occupied and one basal site contribute at partial occupancy.
# Free CHP2 starts at 0.2 U. Its assumed 0.08/T loss gives a free mean lifetime of 12.5 T.
# Supply combines synthesis, maturation and delivery at 0.04 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_nhe1 as nhe
from runs.contributions.l09_turnover import Access
from runs.contributions.l12b_nhe1_chp1 import bare as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-26462, complex-9606.tsv line 1845. Sodium/proton exchanger complex, NHE1-CHP2 variant. CHP2 O43745 x2, SLC9A1 P19634 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 16710297, 31912575. Assumed sites kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    pairing = parameter(0.6 / (U * T), nonnegative=True)
    splitting = parameter(0.15 / T, nonnegative=True)
    allocate = cycle(rate=pairing * left * left / 2,
                     per_cycle=[spend(2, left), form(1, dimer)], publish_extent=True)
    separate = cycle(rate=splitting * dimer,
                     per_cycle=[spend(1, dimer), form(2, left)])
    on = parameter(0.8 / (U * T), nonnegative=True)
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


right = cell.stock(cytosol, "free_chp2", U)
dimer = cell.stock(cytosol, "cpx_26462_slc9a1_free_dimer", U)
single = cell.stock(cytosol, "cpx_26462_one_cofactor", U)
full = cell.stock(cytosol, "cpx_26462_two_cofactors", U)
route = Assembly(
    left=left, right=right, dimer=dimer, single=single,
    full=full,
).named("cpx_26462_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=dimer).named("cpx_26462_dimer_access"),
    Access(pool=single).named("cpx_26462_partial_access"),
    nhe.SurfaceExchange(carrier=single, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=0.99 / T)
        .named("cpx_26462_single_exchange"),
    nhe.SurfaceExchange(carrier=full, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=1.8 / T)
        .named("cpx_26462_full_exchange"),
    nhe.SurfaceExchange(carrier=dimer, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out, turnover=0.18 / T)
        .named("cpx_26462_dimer_exchange"),
    Access(pool=right).named("cpx_26462_free_chain_access"),
    synthesis(right, 0.04 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.08 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
    dimer: 0 * U,
    single: 0 * U,
    full: 0 * U,
}
