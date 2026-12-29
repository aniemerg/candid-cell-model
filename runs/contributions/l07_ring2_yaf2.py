"""Allow the mixed CK2 and YAF2 cohort to recruit either RING paralog.

CPX-2297 Description and identifiers (ECO:0005547) distinguish Q99496
from Q06587 in CPX-2289. PMC4323097 Extended Data Fig 2 and Table S1
identify CK2 phosphorylation of RING1B including Ser168 in vitro.
Use the inhibited state only. H3 acetylation through recruited p300 can
affect methyl substrate supply to the canonical pathway indirectly.

With 0.5 U each of YAF2 and mixed CK2, compare 0.5 U of each core with
the same total supplied as RING1 alone. Equal kinetics imply unchanged
total assembly when only these routes are supplied. Adding RYBP and
CKIIA2 opens another exit for the RING2 pool. Follow assembly extents
and bound p300 to distinguish redistribution from increased output.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_auts2 as a, l07_yaf2 as y
from runs.contributions.l07_rybp import ring2_core
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked

assembled = cell.stock(nucleus, "ring2_yaf2_mixed_ck2", U)
bound = cell.stock(nucleus, "ring2_yaf2_mixed_ck2_p300", U)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}
assembly = y.VariantAssembly(
    available=ring2_core, partner=y.yaf2, ck2=y.mixed_ck2, variant=assembled,
).named("assemble_2297")
recruitment = y.Yaf2Recruitment(
    available=a.p300, complex_site=assembled, recruited=bound,
).named("capture_2297")
writer = a.Auts2Acetylation(
    catalyst=bound, available=unmarked, product=acetylated,
).named("write_2297")
parts: tuple[Component, ...] = (assembly, recruitment, writer)
