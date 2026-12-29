"""Conditional SIK1 activity on free nuclear HDAC4.

PMC2772746 chondrocyte assays support SIK1-dependent HDAC4 Ser246
phosphorylation and nuclear exclusion. PMID 17468767 supports a class
II HDAC route in muscle. Test transfer of that regulation to the
existing adipocyte promoter context only when active SIK1 is supplied.
Follow one representative phosphate and assume permissive other sites,
14-3-3 and rapid export. Ignore return over this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_hdac4 import scaffold
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HdacExclusion(Component):
    source = (
        "P57059 RHEA:17989. Borrow CDK4 rapid ATP exchange and "
        "1/T transfer at unit ATP and kinase. Only unbound scaffold "
        "can exit. Count free, promoter-bound and exported HDAC4."
    )
    kinase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    excluded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=activity * kinase * available * atp,
        per_cycle=[move(1, available, excluded), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_sik1", U)
excluded = cell.stock(cytosol, "excluded_hdac4_ps246", U)
parts: tuple[Component, ...] = (
    HdacExclusion(kinase=active, available=scaffold, excluded=excluded, atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional nuclear kinase pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime like free HDAC4."),
)
start: dict[Stock, Quantity] = {active: 0 * U, excluded: 0 * U}
