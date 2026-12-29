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

PMC9380471 Fig 3G, human PRO-seq. Shoulder/backbone depletion raises
snRNA readthrough. Require one INTS5-containing module on this snRNA
branch and recycle it with enzyme. Assume rapid encounter with intact
INTS5:INTS8, other backbone factors permissive. At matched INTS11 vary
module availability and compare PHAX capture. Readthrough leaves the
eligible window and is retained separately in each RNA balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_phax as export, l06_wdr73 as assembly
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SnrnaEndFormation(Component):
    source = "Borrow Integrator capture hazard of 1/T at unit enzyme and assume 1 T cleavage."
    enzyme: Stock = reads_amount(U)
    shoulder: Stock = reads_amount(U)
    missed: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # Unit shoulder preserves the previous capture hazard. Assume
    # a 10 T mean escape window in the absence of recruitment.
    window = parameter(0.1 / T, nonnegative=True)
    escape = flow(source=incoming, target=missed, rate=window * incoming)
    bind = cycle(
        rate=assembly.termination.activity * enzyme * incoming * shoulder / (1 * U),
        per_cycle=[spend(1, enzyme), spend(1, shoulder), move(1, incoming, engaged)],
    )
    cut = cycle(
        rate=turnover * engaged,
        per_cycle=[move(1, engaged, product), form(1, fragment), form(1, enzyme), form(1, shoulder)],
        publish_extent=True,
    )


u1, u2, first, second, tail1, tail2 = (
    cell.stock(nucleus, name, U) for name in (
        "extended_u1", "extended_u2", "integrator_u1", "integrator_u2",
        "u1_downstream_product", "u2_downstream_product",
    )
)
shoulder = cell.stock(nucleus, "ints5_ints8_module", U)
miss1 = cell.stock(nucleus, "u1_readthrough", U)
miss2 = cell.stock(nucleus, "u2_readthrough", U)
parts: tuple[Component, ...] = (
    Access(pool=shoulder).named("ints5_shoulder_access"),
    Access(pool=u1).named("extended_u1_access"),
    Access(pool=u2).named("extended_u2_access"),
    Access(pool=assembly.active).named("integrator_sn_access"),
    SnrnaEndFormation(enzyme=assembly.active, incoming=u1, shoulder=shoulder, missed=miss1, engaged=first,
                      product=export.u1, fragment=tail1).named("integrator_u1_cut"),
    SnrnaEndFormation(enzyme=assembly.active, incoming=u2, shoulder=shoulder, missed=miss2, engaged=second,
                      product=export.u2, fragment=tail2).named("integrator_u2_cut"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (u1, u2, first, second, tail1, tail2)}
start.update({shoulder: 1 * U, miss1: 0 * U, miss2: 0 * U})
