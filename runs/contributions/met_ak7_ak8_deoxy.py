"""Ciliary AK7 and soluble AK8 can phosphorylate deoxyadenylate.

PMID 21080915, recombinant human Q96M32 and Q96MA6. Use their
apparent dAMP Km values of 28 and 630 micromolar at 1 mM/U, giving
0.028 U and 0.630 U. The AMP measurements remain separate. Assume
the reported apparent midpoints.
Borrow 0.3/T as reference turnover and 1 U ATP midpoint for each
population. ATP is ribose-bearing. Delivery forms one dADP and one
ADP. No dATP, AMP or free phosphate appears in this reaction.

Assume rapid ciliary equilibration of free nucleotides, retaining
the bound dAMP on the corresponding protein. Borrow the intact-track
fraction of l10_ak7 for ciliary loading only. The soluble population
has no such condition. Capture competes with canonical AMP cycling
during residence. Only free sites remain available for their existing
turnover. The initial interval neglects reverse dADP transfer and
assumes permissive Mg. This does not impose a dAMP source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ak1 import damp
from runs.contributions.l10_ak7 import active as ak7
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_ak8 import active as ak8
from runs.contributions.l12_saxo1 import exposed, protected
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeoxyAdenylate7(Component):
    source = (
        "PMID 21080915. Set association to (off + turnover) / midpoint "
        "so the selected half response holds at saturating ATP and full "
        "site availability. Assume escape at 1 times turnover."
    )
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    half = parameter(1 * 0.028 * U, within=(0.0001, 100))
    turnover = parameter(0.5 * 0.3 / T, nonnegative=True)
    capture = cycle(
        rate=(1 + 1) * turnover * enzyme * (available + coated) / (1 * U) * mono / half,
        per_cycle=[move(1, enzyme, bound), spend(1, mono)],
    )
    release = cycle(
        rate=1 * turnover * bound,
        per_cycle=[move(1, bound, enzyme), form(1, mono)],
    )
    transfer = cycle(
        rate=turnover * bound * donor / (1 * U + donor),
        per_cycle=[move(1, bound, enzyme), move(1, donor, spent), form(1, di)],
        publish_extent=True,
    )


class DeoxyAdenylate8(Component):
    source = (
        "PMID 21080915. Set association to (off + turnover) / midpoint "
        "so the selected half response holds at saturating ATP and full "
        "site availability. Assume escape at 1 times turnover."
    )
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(1 * 0.630 * U, within=(0.0001, 100))
    turnover = parameter(0.5 * 0.3 / T, nonnegative=True)
    capture = cycle(
        rate=(1 + 1) * turnover * enzyme * mono / half,
        per_cycle=[move(1, enzyme, bound), spend(1, mono)],
    )
    release = cycle(
        rate=1 * turnover * bound,
        per_cycle=[move(1, bound, enzyme), form(1, mono)],
    )
    transfer = cycle(
        rate=turnover * bound * donor / (1 * U + donor),
        per_cycle=[move(1, bound, enzyme), move(1, donor, spent), form(1, di)],
        publish_extent=True,
    )


held7 = cell.stock(cilium, "ak7_bound_damp", U)
held8 = cell.stock(cytosol, "ak8_bound_damp", U)
parts: tuple[Component, ...] = (
    DeoxyAdenylate7(
        enzyme=ak7, bound=held7, mono=damp, di=dadp, donor=atp_c, spent=adp_c,
        available=exposed, coated=protected,
    ).named("met_ak7_deoxyadenylate"),
    DeoxyAdenylate8(
        enzyme=ak8, bound=held8, mono=damp, di=dadp, donor=atp_c, spent=adp_c,
    ).named("met_ak8_deoxyadenylate"),
    Access(pool=held7).named("met_ak7_deoxy_access"),
    Access(pool=held8).named("met_ak8_deoxy_access"),
)
start: dict[Stock, Quantity] = {held7: 0 * U, held8: 0 * U}
