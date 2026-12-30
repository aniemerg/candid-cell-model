"""Q6NW34. PMID 40413743 reports human RMP64 association with MRP
RNA and dependence of ITS1 site 2 processing, not tRNA processing.
Model a single RMP64 per MRP scaffold. Assume exchange only after
RPP40 and RMP24 departure. Other incoming loaded cohorts already
contain RMP64. Use l04_rmp24 unit-pool assembly and release in 1 T.

Compare equal extra catalytic RNA scaffolds with 0.1 and 1 U free
RMP64 for RMP24 occupancy, post-A1 separation and shared RPP40
available for RNase P. Include every downstream MRP state in RMP64
totals. Only unpaired RMP64 is subject to retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l04_rmp24 as next_step
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rmp64Loading(next_step.shared.RibonucleaseAssembly):
    source = __doc__


free = cell.stock(nucleus, "free_rmp64", U)
scaffold = cell.stock(nucleus, "mrp_before_rmp64_rmp24_rpp40", U)
parts: tuple[Component, ...] = (
    Rmp64Loading(free=free, partners=scaffold, active=next_step.scaffold),
    next_step.RMP24Access(free=free).named("rmp64_access"),
    next_step.RMP24Access(free=next_step.scaffold).named("rmp64_scaffold_access"),
    synthesis(free, 0.1 * U / T, source="Match RMP24 effective nuclear supply."),
    degradation(free, 0.1 / T, source="Borrow free RMP24 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 1 * U, scaffold: 0 * U}


# RMP64 (UniProt Q6NW34, GO:0000172) supplies the nucleus pool read by Rmp64Loading.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RMP64", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
