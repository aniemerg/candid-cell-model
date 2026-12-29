"""MAR02176 RHEA:41897. Human TE2 and FASN reconstitution
PMC4751392 Fig 3 supports early release of C14 in a mammary
context. Select a conditional TE2-associated cohort. Commit one
available FASN dimer and one TE2 until release, an effective
residence assumption rather than a measured stable complex.
The free FASN pool retains its existing lumped C16 route.
Count a single growing chain per occupied dimer, no free ACP.
Six extensions give 2 + 6*3 carbons in, 14 + 6*1 out. Eleven
NADPH through dehydration, then one for trans-2 reduction.
Only free enzymes undergo turnover. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_fasn as fa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_abhd3 import myristate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ShortChainTermination(Component):
    source = (
        "Borrow FASN 1 U/T unit-load NADPH demand divided across "
        "12 oxidations. Assume 1 T final reduction at unit NADPH "
        "and 1 T thioesterase residence. No fitted branching ratio."
    )
    fasn: Stock = reads_amount(U)
    te2: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    entry = parameter(1 / (12 * U * U * U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    grow = cycle(rate=entry * fasn * te2 * primer * extender * donor,
                 per_cycle=[spend(1, fasn), spend(1, te2), spend(1, primer), spend(6, extender),
                            move(11, donor, spent), form(7, coa), form(6, gas), form(1, trans)])
    reduce = cycle(rate=reduction * trans * donor,
                   per_cycle=[move(1, trans, saturated), move(1, donor, spent)], publish_extent=True)
    release = cycle(rate=cleavage * saturated,
                    per_cycle=[spend(1, saturated), form(1, acid), form(1, fasn), form(1, te2)],
                    publish_extent=True)


te2, trans, saturated = (
    cell.stock(cytosol, name, U) for name in (
        "active_olah", "fasn_te2_trans2_c14_acp", "fasn_te2_myristoyl_acp",
    )
)
parts: tuple[Component, ...] = (
    ShortChainTermination(fasn=fa.active, te2=te2, primer=fa.donor, extender=fa.malonyl,
                          coa=fa.coa, gas=fa.gas, donor=fa.nadph, spent=fa.nadp,
                          trans=trans, saturated=saturated, acid=myristate),
    Access(pool=fa.active).named("free_fasn_access"),
    Access(pool=te2).named("free_olah_access"),
    synthesis(te2, 0 * U / T, source="Optional mammary TE2 cohort."),
    degradation(te2, 0.05 / T, source="Borrow FASN 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (te2, trans, saturated)}
