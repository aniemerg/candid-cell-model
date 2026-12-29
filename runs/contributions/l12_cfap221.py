"""Q4G0U5 and R-HSA-9997941. Transfer algal FAP221 calcium-CaM
recruitment to human motile cilia as a hypothesis. Select SPAG17
bearing segments and omit the primary cilium GLI3 pulse. Compare
ENKUR occupancy and SPAG17 return with variable CFAP221 supply.
All assembled forms hold one CFAP221 and one CFAP46/54/74 set.
Add STK36 from completion onward and two tubulin allotments plus
SPAG16, SPAG6 and SPAG17 on docking. Only sensed holds four Ca
and one CaM. No beat or kinase activity inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_c2a import CentralContact, CentralAccess
from runs.contributions.l01_enkur import EnkurinCapture, repaired, calcium
from runs.contributions.l12_spag17 import scaffold
from runs.contributions.l12_stk36 import active, cilium
from runs.nuclear_inventory import cell


class C1dAssembly(CentralContact):
    source = (
        "Assume one functional set per projection. Use ordered "
        "partner capture and docking with 1/(U T) association "
        "and 0.1/T release as for C2a. Ignore other projections "
        "over this assembly window."
    )


class C1dSensing(EnkurinCapture):
    source = (
        "Assume one accessible CaM per CFAP221 and fast exchange "
        "with cytosol. Borrow ENKUR four-ion loading with unit "
        "encounter at 1 U inputs and 1 T residence. Omit CFAP54 sensing."
    )


factor, partners, core, complete, docked, sensed = states = tuple(
    cell.stock(cilium, name, U) for name in (
        "free_cfap221", "cfap46_54_74_sets", "c1d_core", "c1d_stk36",
        "spag17_c1d", "spag17_c1d_cam_ca4",
    )
)
parts: tuple[Component, ...] = (
    C1dAssembly(segment=partners, partner=factor, complex_pool=core).named("c1d_cfap221"),
    C1dAssembly(segment=core, partner=active, complex_pool=complete).named("c1d_stk36"),
    C1dAssembly(segment=scaffold, partner=complete, complex_pool=docked).named("c1d_dock"),
    C1dSensing(adapter=docked, cam=repaired, ca=calcium, bound=sensed),
    *(CentralAccess(pool=s).named(f"c1d_access_{i}")
      for i, s in enumerate((core, active, complete, docked))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
