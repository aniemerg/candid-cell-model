"""RYBP supports a PCGF6 route for either free RING paralog.

CPX-2555 Description, inferred ECO:0005547, assigns H2AK119 writing.
Endoh et al., doi:10.7554/eLife.21064, motivate PCGF6-dependent RING1B
recruitment in mouse ESCs. Apply only the assembly logic to a human
promoter cohort. Reuse the PRC1.6 partner set with unknown (0)
multiplicities and the same basal activity for a neutral paralog
comparison. No extra activity from CK2-inhibited AUTS2 cores.

Supply 0.5 U each PCGF6 complement and RYBP, with YAF2 absent. Compare
the RING1A and RNF2 write totals and combined H2AK119ub when RNF2 loses
activity but still binds. Free and bound RYBP account for one shared
pool across all routes. Existing PR-DUB acts on their pooled marks.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share,
)
from runs.contributions import l07_pcgf6 as p
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus

active = cell.stock(nucleus, "prc16_ring2_rybp", U)
start: dict[Stock, Quantity] = {active: 0 * U}
assembly = p.Assembly(
    ring=ring2, partners=p.pcgf6, reader=rybp, active=active,
).named("assemble_2555")
writer = p.Writer(enzyme=active, available=h2a, modified=h2aub).named("write_2555")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (assembly, writer,
    SharedDraw(pool=active).named("nucleus_prc16_ring2_rybp_shared_draw"))
