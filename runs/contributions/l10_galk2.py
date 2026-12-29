"""Complete GalNAc salvage into the SLC35D1 donor pool.

l02_gm2a owns GALK2, ATP use and GalNAc-1-P. PMID 22595178 human
AGX1 supports GalNAc-1-P + UTP to UDP-GalNAc + PPi. Reuse the AGX2
low-PPi kinetic approximation and compete with that isoform for the
glycan UTP reserve. Restrict each isoform to its modeled substrate
here without inferring strict specificity. Count a salvaged sugar
in either the trapped intermediate or activated donor until use.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_glycan import utp
from runs.contributions.l02_gm2a import product
from runs.contributions.l02_slc35d1 import galnac_c
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_uap1 import GlcNAcActivation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


agx1 = cell.stock(cytosol, "active_uap1_agx1", U)
reaction = GlcNAcActivation(
    enzyme=agx1, nucleotide=utp, sugar=product, activated=galnac_c, diphosphate=ppi,
).named("agx1_galnac_activation")
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=utp).named("glycan_utp_access"),
    synthesis(agx1, 0.1 * U / T, source="Assume equal AGX1 and AGX2 supply."),
    degradation(agx1, 0.1 / T, source="Borrow AGX2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {agx1: 1 * U}
