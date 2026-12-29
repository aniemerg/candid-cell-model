"""TOMT (LRTOMT, COMT2) O-methylates cytosolic dopamine at a low assumed rate.

Reactome R-HSA-8955010 (release 99, Reaction): dopamine + AdoMet ->
3-methoxytyramine + AdoHcy, catalysed by membrane LRTOMT (Q8WZ04).
PMID 18794526 (mouse Comt2, recombinant enzyme and hair cells) reports
catechol O-methyltransferase activity that a deafness missense mutation
reduces. PMID 18953341 gives the human deafness alleles. Later mouse
work used in l07_tomt (PMID 28504928) shows TMC delivery independent
of methyl transfer, so the catalytic route may be minor. No kinetic
constant is available for this enzyme.

Reuse the optional hair-cell TOMT pool of l07_tomt as a retained
catalyst. It starts empty, so the route is silent by default. Reuse
the saturable membrane COMT law of l07_comt on the same cytosolic
catecholamine, SAM and meta product. The dopamine and SAM constants
are borrowed from brain membrane COMT (PMID 7082642). The saturating
turnover is assumed at one tenth of that enzyme's. All are replaceable.

Two inputs limit the step: free cytosolic dopamine, which VMAT1 and
COMT also take, and SAM, shared with the other methyltransferases.
The product joins the 3-methoxytyramine that monoamine oxidase
converts in l05_methoxytyramine, and AdoHcy joins the shared pool.

Compare, at equal dopamine pulse, stored dopamine in l11_vmat1 and
homovanillin formation with and without a TOMT pulse. Implemented
without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T
from runs.contributions.l07_comt import MembraneCOMT, product
from runs.contributions.l07_kmt2a import sah, sam
from runs.contributions.l07_tomt import tomt
from runs.contributions.l11_vmat1 import cargo


class HairCellCOMT(MembraneCOMT):
    source = (
        "R-HSA-8955010, PMID 18794526. Borrow the ordered "
        "initial-rate form and the dopamine and SAM constants of "
        "l07_comt.MembraneCOMT (PMID 7082642, human brain membrane "
        "COMT, 1 U = 3.1 micromolar). Assume 0.1/T turnover at "
        "saturation, set at construction. One methyl per dopamine, "
        "meta product only. TOMT is not consumed."
    )


parts: tuple[Component, ...] = (
    HairCellCOMT(enzyme=tomt, dopamine=cargo, product=product, donor=sam, spent=sah,
                 turnover=0.1 / T).named("l09b_tomt_dopamine"),
)
# No new stock. Cytosolic catecholamine and SAM keep the policies
# already published for them.
start: dict[Stock, Quantity] = {}
