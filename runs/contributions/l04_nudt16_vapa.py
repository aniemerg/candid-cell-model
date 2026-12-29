"""PMID 21337011 demonstrates metal-dependent human NUDT16
RNA decapping, not peptide cleavage. PMID 21224379 reports overlapping
miRNA silencing roles in mouse fibroblasts. Test redundant decapping
on the human miR-106 VAPA cohort, assuming exposed m7G cap after
shortening to 12 A and permissive metal and water. Occupied NUDT16
cannot hydrolyze IDP. Compare VAPA input for IMP recovery and ALDH2
clearance. Both routes yield one m7GDP and one monophosphate body.
XRN1 accounts for the residual 12 AMP in l04_dcp2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cnot6l as target, l04_dcp2 as decay, l04_nudt16 as hydrolase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NudtCap(Component):
    source = "Assume 1 T capture at unit enzyme and 1 T turnover as for IDP, without affinity transfer."
    enzyme: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * enzyme * target,
                 per_cycle=[move(1, target, held), spend(1, enzyme)])
    remove = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, body), form(1, cap), form(1, enzyme)], publish_extent=True)


held = cell.stock(cytosol, "nudt16_short_vapa", U)
parts: tuple[Component, ...] = (
    Access(pool=target.inactive).named("short_vapa_access"),
    Access(pool=hydrolase.active).named("nudt16_access"),
    NudtCap(enzyme=hydrolase.active, target=target.inactive, held=held, body=decay.vapa, cap=decay.cap),
    decay.Decapping(enzyme=decay.dcp2, capped=target.inactive, body=decay.vapa, cap=decay.cap).named("dcp2_vapa"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
