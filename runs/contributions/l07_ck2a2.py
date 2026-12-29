"""AUTS2 recruitment of EP300 at shared H3K27 sites.

CPX-2288 Description (inferred) reports loss of ligase activity and
recruitment of EP300. Gao et al. doi:10.1038/nature13921 observed CK2
suppression of H2A ubiquitination and P300-dependent activation with
related RING1B/PCGF5 complexes. Transfer only the qualitative mechanism
to this RING1 variant. CPX-7544 uses a different RING paralog. Any H2A
effect here must propagate via K27 competition and methyl reading.

Treat the CK2-associated state as established, without simulating
phosphorylation. One functional set per complex is synthetic, with (0)
multiplicities unresolved. Keep structural partner pools closed.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_auts2 as a, l07_yaf2 as y
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked

# Add up to 1 U CKIIA2 sets to compete with CPX-2289 for YAF2 and core.
# Equal assembly and recruitment rates isolate resource partitioning.
# No differential potency between CK2 variants has been established here.
ck2a2 = cell.stock(nucleus, "prc13_ck2a2_sets", U)
assembled = cell.stock(nucleus, "prc13_yaf2_ck2a2", U)
bound = cell.stock(nucleus, "prc13_yaf2_ck2a2_p300", U)
start: dict[Stock, Quantity] = {ck2a2: 0 * U, assembled: 0 * U, bound: 0 * U}
assembly = y.VariantAssembly(
    available=y.core, partner=y.yaf2, ck2=ck2a2, variant=assembled,
).named("assemble_prc13_ck2a2")
recruitment = y.Yaf2Recruitment(
    available=a.p300, complex_site=assembled, recruited=bound,
).named("capture_prc13_ck2a2")
# Q09472 GO:0044017 IDA 383013 supports the shared EP300 substrate choice.
writer = a.Auts2Acetylation(
    catalyst=bound, available=unmarked, product=acetylated,
).named("write_prc13_ck2a2")
parts: tuple[Component, ...] = (assembly, recruitment, writer, RemodelerAccess(pool=ck2a2).named("ck2a2_access"))
