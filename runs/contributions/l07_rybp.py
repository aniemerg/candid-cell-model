"""Route CKIIA2 between alternative PRC1.3 assemblies.

CPX-2291 Description (ECO:0005547) attributes lost ligase activity to
RNF2 Ser168 phosphorylation. Gao et al., doi:10.1038/nature13921, report
CK2 antagonism and p300 recruitment in related PRC1-AUTS2 assays.
PMC5766968, Pcgf3/5 proteomics, supports association with RING1B, RYBP
and CK2, without fixing stoichiometry. Sample preconditioned cores only,
so no phosphorylation flux or direct H2A ubiquitination is introduced.
The existing canonical PCGF4 pool is outside this PCGF3 allocation.

Give the two RING paralog cohorts 0.5 U each and supply equal finite
CKIIA2 and YAF2. Compare adding 0.5 U RYBP with the default empty pulse.
The competition reallocates CKIIA2 and p300 without assuming a potency
difference. Partner sets are retained for the observation, with one
functional set per complex. The rate assumptions follow CPX-2289.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_auts2 as a, l07_yaf2 as y
from runs.contributions.l07_ck2a2 import ck2a2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked

ring2_core = cell.stock(nucleus, "auts2_ring2_pcgf3", U)
rybp = cell.stock(nucleus, "free_rybp", U)
assembled = cell.stock(nucleus, "ring2_rybp_ck2a2", U)
bound = cell.stock(nucleus, "ring2_rybp_ck2a2_p300", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ring2_core, rybp, assembled, bound)}
assembly = y.VariantAssembly(
    available=ring2_core, partner=rybp, ck2=ck2a2, variant=assembled,
).named("assemble_2291")
recruitment = y.Yaf2Recruitment(
    available=a.p300, complex_site=assembled, recruited=bound,
).named("capture_2291")
writer = a.Auts2Acetylation(
    catalyst=bound, available=unmarked, product=acetylated,
).named("write_2291")
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=ring2_core).named("ring2_core_access"),
    RemodelerAccess(pool=rybp).named("rybp_access"),
    assembly, recruitment, writer,
)
