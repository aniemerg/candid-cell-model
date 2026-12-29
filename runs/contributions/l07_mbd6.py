"""Track MBD6 partition between chromocenters and nuclear PR-DUB.

Q96DN6 IDA 605243 and 605256 support chromatin binding and chromocenter
localization. doi:10.1038/s41586-024-07969-x, Fig 3 and Extended Data
Fig 6, links MBD6 to PR-DUB via ASXL1. Assume spatially separate pools
of MBD6 at chromocenters and at other targets for this comparison.
This is not biochemical exclusion of ASXL1 by nucleic acid binding.
Supply 1 U MBD6 with either 0 or 1 U available chromocenter capacity.

CPX-414 identifies BAP1:ASXL1. Replace the implicit enzyme factor in the
existing H2AK119ub erasure flow. One U unassisted complex recovers the
original rate. Assume bound MBD6 doubles access to the pooled substrate.
No additional deubiquitination flow. Count one functional unit per partner
without inferring stoichiometry. MBD6 and slots form closed cohorts.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import methylation as m, protein_turnover as pt
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_yaf2 import Yaf2Recruitment
from runs.nuclear_inventory import cell, nucleus


class Mbd6Capture(Yaf2Recruitment):
    source = (
        "Q96DN6. Reuse reversible 1:1 capture with 1 T unit-input binding "
        "and 2 T residence for both alternatives to isolate site availability."
    )


class PrdubAccess(Component):
    source = "CPX-414. Assume unchanged enzyme activity and enhanced substrate encounter."
    basal: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    removal: Flow = reads_flow(U / T)
    enrichment = parameter(2, nonnegative=True)
    localize = control(
        target=removal,
        replace=removal.baseline * (basal + enrichment * localized) / (1 * U),
    )


mbd6 = cell.stock(nucleus, "available_mbd6", U)
slots = cell.stock(nucleus, "chromocenter_mbd6_slots", U)
occupied = cell.stock(nucleus, "chromocenter_mbd6", U)
prdub = cell.stock(nucleus, "active_bap1_asxl1", U)
associated = cell.stock(nucleus, "mbd6_bap1_asxl1", U)
start: dict[Stock, Quantity] = {
    mbd6: 0 * U, slots: 1 * U, occupied: 0 * U, prdub: 1 * U, associated: 0 * U,
}
centers = Mbd6Capture(available=mbd6, complex_site=slots, recruited=occupied).named("mbd6_centers")
complexes = Mbd6Capture(available=mbd6, complex_site=prdub, recruited=associated).named("mbd6_prdub")
access = PrdubAccess(basal=prdub, localized=associated, removal=m.prdub.remove)
parts: tuple[Component, ...] = (
    centers, complexes, access,
    RemodelerAccess(pool=mbd6).named("mbd6_access"),
    RemodelerAccess(pool=prdub).named("prdub_access"),
    pt.synthesis(prdub, 0.05 * U / T, source="Assume assembled supply balances basal loss."),
    pt.degradation(prdub, 0.05 / T, source="Assume 20 T free lifetime. Bound complex protected."),
)
