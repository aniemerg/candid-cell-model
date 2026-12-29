"""A canonical PRC1 assembly branch sharing RING1A with PCGF6.

CPX-2601 describes contacts of RING with CBX and PCGF2 with PHC.
doi:10.1038/s41594-026-01885-6, reconstituted canonical PRC1, implicates
PHC2 in productive ubiquitin transfer. CBX7 engagement of methylated H3
did not measurably boost activity in that assay. Require complete sets
for this cohort and omit additional methyl stimulation. Transfer from
the tested preparation to alternative subunits remains hypothetical.

One functional equivalent per partner leaves (0) stoichiometry unresolved.
The four-way rate approximates unsaturated stepwise capture at low occupancy.
Use the reversible PCGF6 scale at 1 U each, with identical basal writer
activity as a neutral comparison. The existing CPX-7544 cohort remains
preassembled. All additional structural cohorts start absent and closed.
Supply 0.5 U each PCGF2, CBX7 and PHC2 alongside a PCGF6/RYBP pulse to
compete for RING1A and H2A. PHC and CBX pools are shared across variants.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pcgf6 import Writer, ring1
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus


class CanonicalAssembly(Component):
    source = "CPX-2601 and related canonical rosters. Assume 2 T mean residence."
    ring: Stock = reads_amount(U)
    pcgf: Stock = reads_amount(U)
    cbx: Stock = reads_amount(U)
    phc: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=association * ring * pcgf * cbx * phc,
        per_cycle=[spend(1, ring), spend(1, pcgf), spend(1, cbx), spend(1, phc), form(1, active)],
        publish_extent=True,
    )
    separate = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, ring), form(1, pcgf), form(1, cbx), form(1, phc)],
    )


def complete(accession: str, ring: Stock, pcgf: Stock, cbx: Stock,
             phc: Stock, active: Stock) -> tuple[Component, ...]:
    return (
        CanonicalAssembly(ring=ring, pcgf=pcgf, cbx=cbx, phc=phc, active=active).named(
            "assemble_" + accession
        ),
        Writer(enzyme=active, available=h2a, modified=h2aub).named("write_" + accession),
    )


pcgf2 = cell.stock(nucleus, "free_pcgf2", U)
pcgf4 = cell.stock(nucleus, "free_pcgf4", U)
cbx4 = cell.stock(nucleus, "free_cbx4", U)
cbx6 = cell.stock(nucleus, "free_cbx6", U)
cbx7 = cell.stock(nucleus, "free_cbx7", U)
cbx8 = cell.stock(nucleus, "free_cbx8", U)
phc1 = cell.stock(nucleus, "free_phc1", U)
phc2 = cell.stock(nucleus, "free_phc2", U)
pools = (pcgf2, pcgf4, cbx4, cbx6, cbx7, cbx8, phc1, phc2)
active = cell.stock(nucleus, "prc1_2601", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*pools, active)}
parts: tuple[Component, ...] = (
    *(RemodelerAccess(pool=s).named("access_" + s.key.replace(".", "_")) for s in pools),
    *complete("2601", ring1, pcgf2, cbx7, phc2, active),
)
