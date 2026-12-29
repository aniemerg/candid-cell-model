"""Conditional CDK4-dependent removal of nuclear GATA4.

OPM-P11802-P43694. PMID 21447557 links direct phosphorylation
by cyclin D1-CDK4 to GATA4 loss in cultured cells and studies mouse
embryonic myocardium. PMID 25241353 reports enhanced cardiogenic
activity in another setting. Select the degradation-sensitive context
only. No intestinal coupling or universal sign intended.

With GIP sites absent and a cardiac NPPA pulse compare permission
zero and one at equal cyclin D1-CDK4. Track HAND2 and p300 capture.
Assume one effective phosphate commits free GATA4 to disposal and
that promoter binding protects it. Count marked, free and promoter
states plus cumulative loss against input. No specific site assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_ubtf import active, atp_c, adp_c
from runs.contributions.l06_gip_expression import factor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CardiacCommitment(Component):
    source = (
        "PMID 21447557. Use 1/(U² T) nuclear CDK transfer. "
        "Permission represents an available downstream disposal pathway."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    permission = parameter(0, within=(0, 1))
    k = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=permission * k * kinase * free * atp,
                 per_cycle=[move(1, free, committed), move(1, atp, adp)], publish_extent=True)


marked = cell.stock(nucleus, "cdk4_marked_gata4_for_disposal", U)
route = CardiacCommitment(kinase=active, free=factor, committed=marked, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    degradation(marked, 0.5 / T, source="Assume 2 T mean disposal delay, including phosphate loss."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
