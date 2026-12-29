"""CKIIA1 occupancy of the RING2–RYBP branch of PRC1.3.

CPX-2295 (ECO:0005547) describes an AUTS2-bound activating state. In
Gao et al. (PMC4323097, Fig. 3 and Extended Data Fig. 2), CK2 phosphorylated
RING1B at multiple sites in biochemical assays. Use the suppressed state
without assigning the effect to a single residue or inferring CK2 isoform
specificity. No additional H2AK119ub reaction is justified. The canonical
CPX-7544 pool is already assembled and does not exchange RING2 here.

Supply 0.5 U preformed CKIIA1 sets alongside a finite RING2 core and RYBP
pulse. Assembly competes with the CKIIA2 route. Each assembled complex
retains one functional set of each partner during reversible EP300 binding.
Use identical assembly and reader timescales so only abundance differs.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_auts2 as a, l07_yaf2 as y
from runs.contributions.l07_rybp import ring2_core, rybp
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked

ck2a1 = cell.stock(nucleus, "prc13_ck2a1_sets", U)
assembled = cell.stock(nucleus, "ring2_rybp_ck2a1", U)
bound = cell.stock(nucleus, "ring2_rybp_ck2a1_p300", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ck2a1, assembled, bound)}
assembly = y.VariantAssembly(
    available=ring2_core, partner=rybp, ck2=ck2a1, variant=assembled,
).named("assemble_2295")
recruitment = y.Yaf2Recruitment(
    available=a.p300, complex_site=assembled, recruited=bound,
).named("capture_2295")
writer = a.Auts2Acetylation(
    catalyst=bound, available=unmarked, product=acetylated,
).named("write_2295")
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=ck2a1).named("ck2a1_sets_access"),
    assembly, recruitment, writer,
)
