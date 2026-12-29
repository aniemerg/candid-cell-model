"""PMID 19075007. Apply recombinant collagen galactosyltransferase
activity to a comparator with one accessible alpha2(I) Hyl and
optional COLGALT2 expression. No evidence for chain preference
assumed. Use a prehydroxylated ER pulse instead of directly
supplying completed alpha2 chains. Resolve a window before set
formation distinct from the later alpha1(I) window. Glucosylation
and galactosylation can both be bypassed.

Compare alpha112 type I set formation, free COLGALT1 available
for alpha1(I) and LH3 donor exchange at fixed alpha2(I) supply.
Each held or post-transfer state retains one chain and its enzyme.
One UDP per galactose and one per glucose after LH3 unloading.
Count all outcomes once in the shared TENT5A alpha2 chain pool.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col10_glycan import CollagenCapture, second
from runs.contributions.l02_plod1 import TypeOneSugars, colgalt1, galactose, udp, loaded, spent
from runs.contributions.l04_tent5a import second as alpha2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


hyl, gal_hyl, bound1, post1, bound2, post2 = states = tuple(cell.stock(cytosol, "er_col1a2_" + name, U)
    for name in ("hyl", "gal_hyl", "hyl_colgalt1", "gal_hyl_colgalt1", "hyl_colgalt2", "gal_hyl_colgalt2"))
parts: tuple[Component, ...] = (
    TypeOneSugars(bound=bound1, modified=post1, first=colgalt1, loaded=loaded, hyl=hyl,
                  intermediate=gal_hyl, ready=alpha2[4], gal=galactose, spent=spent,
                  udp=udp).named("col1a2_sugar_window"),
    CollagenCapture(free=second, held=bound2, modified=post2, half=(33.5 / 20) * U,
                    site=hyl, donor=galactose, udp=udp, product=gal_hyl).named("col1a2_colgalt2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
