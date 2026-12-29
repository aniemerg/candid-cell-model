"""R-HSA-1474213. Soluble MMP1 shares type I and III substrates.

PMID 8999957 and PMC3199499 support greater type III activity.
Use the same encounter, opening and serial cutting topology as type I.
Assume twice the effective opening rate, a directional comparison
rather than a fitted rate ratio or assignment of the preference to a
known elementary step. Capture and dissociation remain identical.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_mmp1 import active, InterstitialCollagenase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


bound, opened, once, twice, long, short = states = tuple(
    cell.stock(cytosol, "matrix_mmp1_iii_" + label, U)
    for label in ("bound", "unwound", "one_cut", "two_cuts", "long", "short")
)
route = InterstitialCollagenase(enzyme=active, substrate=third, bound=bound,
                               open_helix=opened, once=once, twice=twice,
                               long=long, short=short, unwind=1 / T).named("mmp1_type_iii")
parts: tuple[Component, ...] = (route,)
# At fixed type I and MMP1 vary the type III pulse. Compare MMP1
# availability and MMP13 capture. Count the four occupied complexes
# in both type III and enzyme totals and add 0.75 long + 0.25 short
# to type III equivalents separately from MMP13/MMP14 fragment sets.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
