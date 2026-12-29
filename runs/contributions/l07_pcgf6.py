"""PRC1.6 competes for H2AK119 and the same RYBP used by PRC1.3.

CPX-2305 Description (inferred) motivates a RING1A ligase. Endoh et al.
doi:10.7554/eLife.21064 and PMC5314173 report mouse ESC recruitment and
assembly results. Borrow PCGF6-dependent tethering, without transferring
locus specificity or requiring a pre-existing K27 mark. Assembly alone
does not establish cellular mark yield. Catalytic strength is adjustable.

Model one functional set each of RING, adaptor and PCGF6 with its partners
(multiplicities unresolved). The latter includes promoter-targeting capacity.
Supply 0.5 U each PCGF6 sets and free RYBP to activate this optional route.
Only unassembled RING is replaced. The RING1 allocated to preformed
AUTS2 cores remains in that cohort throughout the interval.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rybp import rybp
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = "PCGF6 bridge. Assume PRC1.3-scale encounter and 2 T mean residence."
    ring: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=association * ring * partners * reader,
        per_cycle=[spend(1, ring), spend(1, partners), spend(1, reader), form(1, active)],
    )
    leave = cycle(
        rate=dissociation * active,
        per_cycle=[spend(1, active), form(1, ring), form(1, partners), form(1, reader)],
    )


class Writer(Component):
    source = (
        "CPX-2305. Assume CPX-7544 basal flux at 1 U enzyme, buffered "
        "charged ubiquitin and common site access. Existing PR-DUB erases both."
    )
    enzyme: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    activity = parameter(0.15 / (U * T), nonnegative=True)
    write = flow(
        source=available, target=modified, rate=activity * enzyme * available,
        publish_total=True,
    )


class H2AAccess(Component):
    source = "Split encounters with free H2A proportionally at a synthetic 2/T ceiling."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)


ring1 = cell.stock(nucleus, "free_ring1a", U)
pcgf6 = cell.stock(nucleus, "pcgf6_partner_sets", U)
active = cell.stock(nucleus, "prc16_ring1_rybp", U)
start: dict[Stock, Quantity] = {ring1: 1 * U, pcgf6: 0 * U, active: 0 * U}
assembly = Assembly(ring=ring1, partners=pcgf6, reader=rybp, active=active).named("assemble_2305")
writer = Writer(enzyme=active, available=h2a, modified=h2aub).named("write_2305")
parts: tuple[Component, ...] = (
    synthesis(ring1, 0.05 * U / T, source="Balance loss at a free RING1A pool of 1 U."),
    degradation(ring1, 0.05 / T, source="Assume a 20 T free lifetime as for SMARCA2."),
    RemodelerAccess(pool=ring1).named("ring1a_access"),
    RemodelerAccess(pool=pcgf6).named("pcgf6_access"),
    H2AAccess(available=h2a), assembly, writer,
)
