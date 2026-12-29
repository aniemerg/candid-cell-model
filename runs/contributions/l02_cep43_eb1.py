"""UPB-O95684-Q5VT06. What the CEP350:FOP (CEP43) pair does next:
it brings EB1 to the centrosome and anchors microtubule ends.

PMID 16314388 (human cultured cells, siRNA and binding assays): the
C-terminal domain of CAP350 binds FOP directly, both sit at the
centrosome through the cell cycle, FOP binds EB1 and is needed for
centrosomal EB1, and depleting CAP350, FOP or EB1 loses microtubule
anchoring and disorganizes the network. No affinity or copy number
at the centrosome is reported. Hepatocyte CEP350 3.92e3 copies per
cell (PMID 35579278, EV2 Tab3 row 6301) is a whole-cell total and
cannot set the centriolar amount in U.

Coded here: the centriolar CEP350:FOP pair of l01_cep19 captures
one EB1 dimer from the soluble pool that plus-end routes use
(l12_mapre1, l01_kif18b, l01_map1b_eb), and the loaded scaffold
holds one terminal polymer equivalent, as the ninein routes of
l12_ccdc120 and l12_pcnt_nin do. So an occupied pair is not free to
localize CEP19 for the RABL2B ciliary route or to hold CEP78, EB1
at the centrosome is absent from growing tips, and anchored ends
compete with ninein sites for polymer. Whether EB1 and CEP19 can
share one FOP is not established; exclusion is assumed here.
Nothing happens without centriolar CEP350, free FOP and EB1, all
absent by default. No whole-microtubule count or network shape is
inferred. Count the pair and EB1 in both new states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cep19 import pair
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mapre1 import eb1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentrosomalEb1(BAF45Binding):
    source = (
        "PMID 16314388 FOP binds EB1. Assume one EB1 dimer per "
        "CEP350:FOP pair, 1/(U T) encounter and 2 T residence, the "
        "scales l01_cep19 uses for the pair itself. Uncalibrated."
    )


class EndAnchor(BAF45Binding):
    source = (
        "PMID 16314388 loss of anchoring without CAP350, FOP or EB1. "
        "Borrow the ninein end capture 1/(U T) and 4 T retention of "
        "l12_ccdc120. One terminal polymer equivalent per site."
    )


loaded, anchored = states = tuple(cell.stock(cytosol, name, U) for name in (
    "centriolar_cep350_fop_eb1", "centriolar_cep350_fop_eb1_end",
))
parts: tuple[Component, ...] = (
    CentrosomalEb1(scaffold=pair, partner=eb1, assembled=loaded).named("l02_cep43_eb1_capture"),
    EndAnchor(scaffold=loaded, partner=polymer, assembled=anchored,
              release=0.25 / T).named("l02_cep43_end_anchor"),
    Access(pool=loaded).named("l02_cep43_eb1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
