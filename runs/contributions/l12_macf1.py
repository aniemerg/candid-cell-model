"""Q9UPN3 isoform 2. PMID 27693509 reports CAMSAP3 and ACF7
coupling noncentrosomal minus ends to actin in Caco2 cells.
Compare PLEKHA7 anchoring at matched CAMSAP3 ends while varying
MACF1. Both new states hold one CAMSAP3, minus end, lattice dimer
and MACF1 unit. Only the bridge also withholds one ACTB polymer
equivalent. No additional microtubule substrate introduced.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l01_camsap3 import protected
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalCrosslink(BAF45Binding):
    source = (
        "Assume MACF1 encounters a CAMSAP3-coated end before "
        "actin attachment. Use independent sequential contacts "
        "with PLEKHA7-like 1/(U T) capture and 2 T residence. "
        "Require reverse release before junctional redistribution."
    )


free, docked, bridge = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("available_macf1_iso2", "camsap3_end_macf1", "camsap3_end_macf1_actb")
)
parts: tuple[Component, ...] = (
    CorticalCrosslink(scaffold=protected, partner=free, assembled=docked).named("camsap3_macf1"),
    CorticalCrosslink(scaffold=docked, partner=filament, assembled=bridge).named("macf1_actb"),
    Access(pool=free).named("macf1_access"),
    Access(pool=docked).named("macf1_end_access"),
    synthesis(free, 0 * U / T, source="Optional epithelial MACF1 pulse."),
    degradation(free, 0.05 / T, source="Assume mean free lifetime ten tether residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
