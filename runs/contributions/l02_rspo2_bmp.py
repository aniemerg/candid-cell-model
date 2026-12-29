"""Q6UXX9. Does ZNRF3 availability couple LGR6 to BMP reception?

doi:10.1038/s41467-020-19373-w, cell binding and internalization
and Xenopus evidence for RSPO2-dependent BMPR1A withdrawal. Use
the ALK3-containing interpretation of the shared BMP2 competence
units in l01_neo1. One exposed ALK3 site limits one unit. Loss of
that site removes competence without assigning type II chain fate.
Treat this bridge as exclusive with LGR6 occupancy and restrict
entry to free sites. Track commitment to uptake, leaving subsequent
lysosomal processing, tag requirements and recycling unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_lgr5 import RspoBridge
from runs.contributions.l03_lgr6 import ligand
from runs.contributions.l06_sostdc1 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_znrf3 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ALK3Uptake(Component):
    source = "Assume 1 T uptake like ligase withdrawal and co-internalization of the bridge."
    occupied: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    withdraw = flow(source=occupied, target=inside, rate=entry * occupied, publish_total=True)


pair, bridge, internal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_alk3_rspo2", "surface_alk3_rspo2_znrf3", "internal_alk3_rspo2_znrf3",
))
parts: tuple[Component, ...] = (
    Access(pool=ligand).named("rspo2_external_access"),
    Access(pool=pair).named("alk3_rspo2_access"),
    Access(pool=bridge).named("alk3_rspo2_bridge_access"),
    RspoBridge(core=free, partner=ligand, bound=pair, off=0.5 / T).named("alk3_bind_rspo2"),
    RspoBridge(core=pair, partner=active, bound=bridge, off=0.5 / T).named("alk3_recruit"),
    ALK3Uptake(occupied=bridge, inside=internal),
)
# Compare BMP2-driven SMAD1 phosphorylation across LGR6 amounts at
# fixed RSPO2 and ZNRF3. All three states count one ligand and one
# ALK3 site. Only bridge and internal retain a ligase.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
