"""Q5TA45, PMID 16239144. Human Integrator recruitment and U1/U2
3-prime processing motivate a capped nascent snRNA pulse retaining a
competent Pol II CTD context. Count RNA only, without withdrawing or
returning additional polymerase. Assume a single INTS11-containing
complex retained through cleavage, buffered water, metals and secondary
trimming. Split each RNA into a PHAX-eligible precursor and one
downstream fragment. Fragments count events, not equal mass.

Compare matched WDR73 and INTS11 with and without pre-U2 for U1
export and paused polymerase termination. Bound complexes compete
with free Integrator uses including turnover. Account for both bound
states in the active enzyme total and each in its own precursor balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_phax as export, l06_wdr73 as assembly
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SnrnaEndFormation(Component):
    source = "Borrow Integrator capture hazard of 1/T at unit enzyme and assume 1 T cleavage."
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=assembly.termination.activity * enzyme * incoming,
        per_cycle=[spend(1, enzyme), move(1, incoming, engaged)],
    )
    cut = cycle(
        rate=turnover * engaged,
        per_cycle=[move(1, engaged, product), form(1, fragment), form(1, enzyme)],
        publish_extent=True,
    )


u1, u2, first, second, tail1, tail2 = (
    cell.stock(nucleus, name, U) for name in (
        "extended_u1", "extended_u2", "integrator_u1", "integrator_u2",
        "u1_downstream_product", "u2_downstream_product",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=assembly.active).named("integrator_sn_access"),
    SnrnaEndFormation(enzyme=assembly.active, incoming=u1, engaged=first,
                      product=export.u1, fragment=tail1).named("integrator_u1_cut"),
    SnrnaEndFormation(enzyme=assembly.active, incoming=u2, engaged=second,
                      product=export.u2, fragment=tail2).named("integrator_u2_cut"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (u1, u2, first, second, tail1, tail2)}
