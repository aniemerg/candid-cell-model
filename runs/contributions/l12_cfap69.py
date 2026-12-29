"""Reactome R-HSA-9997537, PMID 35578023 and A5D8W1.
Transfer algal and mouse central-pair topology to a conditional human
cohort. Follow the SPAG6 segment before C2 decorations. Count two
tubulin allotments and one each of SPAG16 and SPAG6 per docked core.
Vary CFAP69 at fixed SPEF2 and compare SPAG6 return and downstream
tubulin availability. Omit the uncertain peripheral set in R-HSA-9997534.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_c2a import CentralAccess, CentralContact
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spag17 import base, scaffold, seventeen
from runs.nuclear_inventory import cell


class C1bContact(CentralContact):
    source = (
        "Assume preassociation of one local SPEF2 and CFAP69 set "
        "before docking. SPAG17 binding is independent. Require core "
        "release before SPAG6 release or progression to C2 capture. "
        "Borrow C2a capture at 1/(U T) and dissociation at 0.1/T."
    )


spef2, cfap69, core, docked, full = states = tuple(
    cell.stock(cilium, name, U) for name in (
        "spef2_sets", "cfap69_sets", "spef2_cfap69", "spag16_spag6_c1b_core",
        "spag16_spag6_spag17_c1b_core",
    )
)
parts: tuple[Component, ...] = (
    C1bContact(segment=spef2, partner=cfap69, complex_pool=core).named("c1b_core"),
    C1bContact(segment=base, partner=core, complex_pool=docked).named("c1b_base"),
    C1bContact(segment=scaffold, partner=core, complex_pool=full).named("c1b_scaffold"),
    C1bContact(segment=docked, partner=seventeen, complex_pool=full).named("c1b_spag17"),
    CentralAccess(pool=core).named("c1b_core_access"),
    CentralAccess(pool=docked).named("c1b_base_access"),
    CentralAccess(pool=full).named("c1b_full_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
