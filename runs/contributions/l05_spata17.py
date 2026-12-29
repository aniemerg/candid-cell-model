"""R-HSA-9997521. Resolve the C1a stalk and head within C1a-c-e.
Mouse sperm in situ structure doi:10.1038/s41422-025-01135-2 Fig 2a
places three CaM on SPATA17 contacting SPAG6, with a SPAG17-DPY30
head. Extrapolate that local topology only to a human motile cilium.
Treat CFAP119 and other head partners as one supplied set with
ciliary DPY30, distinct from nuclear ASH2L complexes. Leave C1c/e
and any STK36 dependence unresolved.

Compare ENKUR capture and C1d docking with different SPATA17 input.
Count one SPATA17 in each loaded state and one, two or three CaM by
occupancy. Docked and headed retain three CaM, two tubulin allotments
and the existing SPAG16/6/17 segment. Only headed retains a head set.
Assume no concurrent C1d addition to these segments during assembly.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_c2a import CentralContact, CentralAccess, cilium
from runs.contributions.l02_msra import repaired
from runs.contributions.l12_spag17 import scaffold
from runs.nuclear_inventory import cell


class StalkContact(CentralContact):
    source = (
        "Borrow C2a binding 1/(U T) and release 0.1/T. Assume sequential "
        "structural CaM loading before docking, with rapid cytosol exchange "
        "and no required Ca loading. Select the repaired CaM cohort. "
        "Use one matched head complement per stalk, copy counts unresolved."
    )


free, one, two, three, docked, complement, headed = states = tuple(
    cell.stock(cilium, "c1a_" + name, U) for name in (
        "spata17", "spata17_cam", "spata17_cam2", "spata17_cam3",
        "spag17_stalk", "dpy30_cfap119_sets", "spag17_stalk_head",
    )
)
parts: tuple[Component, ...] = (
    StalkContact(segment=free, partner=repaired, complex_pool=one).named("spata17_first_cam"),
    StalkContact(segment=one, partner=repaired, complex_pool=two).named("spata17_second_cam"),
    StalkContact(segment=two, partner=repaired, complex_pool=three).named("spata17_third_cam"),
    StalkContact(segment=scaffold, partner=three, complex_pool=docked).named("spata17_dock"),
    StalkContact(segment=docked, partner=complement, complex_pool=headed).named("spata17_head"),
    *(CentralAccess(pool=s).named(f"spata17_access_{i}")
      for i, s in enumerate((one, two, three, docked))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
