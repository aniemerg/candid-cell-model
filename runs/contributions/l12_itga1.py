"""P56199, PMID 15592458. Collagen adhesion promotes integrin
alpha1 tail association with TCPTP and reduces EGFR phosphorylation.
Select collagen IV and use the existing single pY1045 as a proxy for
a reversible EGFR phosphotyrosine. Site specificity is unestablished.
Compare Cbl capture at fixed EGF and varying alpha1 adhesion. Use
ligand-bearing l09_egf receptor input only. Active retains one
collagen IV adhesion, including talin, and one phosphatase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_integrin_iv import first
from runs.contributions.l09_egf import receptor, bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaOnePhosphatase(Component):
    source = (
        "Assume one accessible PTPN2 per adhesion with the same "
        "1/(U T) encounter and 2 T residence as matrix binding. "
        "Require release before adhesion loss. Match Cbl capture "
        "at unit enzyme. Buffer water and retain EGF after hydrolysis."
    )
    contact: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    rate = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=on * contact * phosphatase,
                    per_cycle=[move(1, contact, active), spend(1, phosphatase)])
    release = cycle(rate=off * active, per_cycle=[move(1, active, contact), form(1, phosphatase)])
    remove = cycle(rate=rate * active * marked,
                   per_cycle=[move(1, marked, reset), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "itga1_accessible_ptpn2", U)
active = cell.stock(cytosol, "collagen_iv_itga1_itgb1_talin_ptpn2", U)
parts: tuple[Component, ...] = (
    AlphaOnePhosphatase(contact=first, phosphatase=free, active=active,
                        marked=receptor, reset=bound, pi=phosphate_c),
    Access(pool=first).named("alpha1_iv_ptpn2_access"),
    Access(pool=free).named("itga1_ptpn2_access"),
    Access(pool=receptor).named("egfr_cbl_ptpn2_access"),
    synthesis(free, 0 * U / T, source="Optional adhesion-accessible PTPN2 delivery."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime and protection at adhesion."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
