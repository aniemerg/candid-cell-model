"""PMID 25686604. Reconstituted membrane fusion supports
oligomeric ATG14 stabilization of STX17-SNAP29 before VAMP8
engagement. Select the generic closed-carrier pulse only. Use a
finite late oligomer cohort separate from Beclin-associated ATG14.
Count primed sets in the SNARE balance. The same RAB2A ceiling,
lysosome slot, NSF reset and downstream processing still apply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatePriming(InhibitorBinding):
    source = (
        "Reserve one functional SNARE set per ATG14 oligomer. "
        "Assume 1 T encounter at unit partner and 2 T residence. "
        "VAMP8 is reserved, without claiming direct ATG14 binding."
    )


class AssistedFusion(Component):
    source = (
        "Assume twofold faster fusion than unprimed SNAREs to represent "
        "enhanced pairing. Release ATG14 at formation of one cis set."
    )
    primed: Stock = reads_amount(U)
    oligomer: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    fuse = cycle(rate=gain * ph.fusion.pairing * closed * primed * slot,
                 per_cycle=[move(1, closed, delivered), move(1, slot, spent), spend(1, primed),
                            form(1, oligomer), form(1, cis), form(1, outer)], publish_extent=True)


oligomer = cell.stock(cytosol, "late_atg14_oligomer", U)
primed = cell.stock(cytosol, "atg14_primed_stx17_sets", U)
parts: tuple[Component, ...] = (
    LatePriming(inhibitor=oligomer, partner=ph.ready, bound=primed),
    Access(pool=primed).named("atg14_primed_snare_access"),
    AssistedFusion(primed=primed, oligomer=oligomer, closed=ph.closed, delivered=ph.delivered,
                   slot=ph.lys.ready, spent=ph.lys.spent, cis=ph.cis, outer=ph.outer),
)
start: dict[Stock, Quantity] = {oligomer: 0 * U, primed: 0 * U}
