"""R-HSA-3108203. Resolve competing E2 charges at PRC1-bound CtBP1.

PMIDs 20098713 and 20176810 support PC2/CBX4 as the SUMO ligase.
Select the existing RNF2-PCGF4-CBX4-PHC2 assembly. Its RING and
CBX4 activities are distinct. Total CBX8 copies in hepatocytes
cannot specify this active CBX4-containing fraction. Do not add
another complex, cofactor or histone flux.

Assume SUMO2 and SUMO3 share the K428 retention effect used for
SUMO1 (PMID 12769861). Follow a first-pass pulse, with no subsequent
paralog-specific behavior. Each transfer returns one PRC1 and one
UBC9 and places one CtBP1 in the competent nuclear pool. Count one
retained tag per cumulative transfer, including downstream loss.
At fixed mobile CtBP1, compare charged SUMO1 alone to equal SUMO1
plus charged SUMO2. Faster release can free CBX4 for FLASH while
diverting SUMO2 from DDX5 and favoring CtBP1 capture at CDH1.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l07_pc2_ctbp as c, l10_sumo2 as two, l10_sumo3 as three


class CtBPAlternate(c.CtBPRetention):
    source = "R-HSA-3108203. Borrow SUMO1 1/(U T) bound-complex rate for each E2 paralog."


parts: tuple[Component, ...] = tuple(
    CtBPAlternate(bound=c.held, marked=c.ctbp1, ligase=c.active, loaded=pool.charged,
                  spent=c.free).named("ctbp1_" + name)
    for name, pool in (("sumo2", two), ("sumo3", three))
)
start: dict[Stock, Quantity] = {}
