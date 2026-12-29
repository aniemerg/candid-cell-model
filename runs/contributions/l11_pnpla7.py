"""Compare choline recovery with LPCAT2 reacylation at fixed LPC.

Sum PNPLA6 and PNPLA7 hydrolysis extents for released fatty acids
and GPC. Track GPCPD1 consumption and other GPC sources separately.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_pnpla6 import LpcHydrolysis, acid, gpc, lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ErLpcCleavage(LpcHydrolysis):
    source = (
        "Q6ZV29 RHEA:15177 R-HSA-8847912. PMID 42815479 myoblasts "
        "and mouse muscle support LPC to GPC to choline. Select the "
        "human ER fraction, excluding lipid droplets. Assume common "
        "1-acyl LPC access and borrow PNPLA6 dilute turnover 1/T at "
        "unit substrate. Pool chain lengths and buffer water and H+."
    )


active = cell.stock(cytosol, "er_pnpla7_active", U)
parts: tuple[Component, ...] = (
    ErLpcCleavage(enzyme=active, substrate=lpc, head=gpc, acid=acid),
    # Supply moved to l06b_pnpla7_insulin, which owns it alone. The fixed
    # 0 U/T input here absorbed the fasting induction and insulin
    # suppression PMID 18086666 measures for this enzyme; that is now
    # written as a state-dependent rate. This file keeps the only loss.
    degradation(active, 0.02 / T, source="Borrow PNPLA6 50 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
