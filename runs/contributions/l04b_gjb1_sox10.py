"""Give connexin 32 a maker: the nerve GJB1 promoter with SOX10, EGR2 and
the NAB brake, feeding the ER chain that builds mixed connexons.

Reactome R-HSA-9618725 "SOX10, EGR2 and NAB proteins bind the GJB1
promoter" (human release 99, in R-HSA-9619665 EGR2 and SOX10-mediated
initiation of Schwann cell myelination), with NAB1 and NAB2 listed as
input and output alongside the two activators.

Which promoter, resolved from the source. PMID 8842374 (Neuhaus et al.,
Biosci Rep 1996) shows the human connexin32 gene is transcribed from two
tissue-specific promoters, so "the GJB1 promoter" is ambiguous until
fixed: this element is the nerve-specific one, which PMID 11734543
(Bondurand et al., Hum Mol Genet 2001) maps as directly regulated by
SOX10 in human cells, with mutations in it causing the X-linked form of
Charcot-Marie-Tooth disease. PMID 25974668 (Lopez-Anido et al., Glia
2015) shows SOX10 occupancy differing between myelinating glia, which is
why this is a conditional cohort rather than a standing site. PMID
16136673 (Le et al., Nat Neurosci 2005) shows Nab proteins are essential
for peripheral nervous system myelination, the basis for the brake here.
The liver promoter is a separate transcript with its own factors and is
not modelled, which matters because the Cx32 protein pool this feeds was
built for a hepatocyte context: supplying the nerve element does not make
the cell a Schwann cell, it only gives that pool one source.

What the output feeds, which is the point. l11_ergic_connexin had the
whole Cx32 route, folded ER chain to COPII budding to Golgi to ERGIC
monomer to mixed 3:3 connexons with the Cx26 of l01_gjb2 and on to the
surface through the exocyst, but its folded ER pool started empty with no
maker, so nothing ever entered it. This arm makes that chain: message
from the occupied element, translated at SEC61, inserted into the ER as
folded Cx32. More EGR2 therefore means more mixed GJB1:GJB2 connexons at
the surface and more COPII and exocyst capacity spent getting them there.

Molecular form of the product. Cx32 is a four-pass membrane protein
without a cleaved signal peptide, so unlike the MPZ chain of l01_mpz and
the MAG chain of l04b_mag_egr2 this one takes the SEC61 insertion and
stops: no signal peptidase step is added, and the insertion product is
the folded ER pool itself. Oligomerisation, the hexamer stoichiometry and
the Cx26 partnership all stay with l11_ergic_connexin.

How the brake works here. The NABs do not block DNA binding, so a masked
element keeps its SOX10 and EGR2 and simply makes nothing, the geometry
l04_nab1 and l07_egr2_nab2 already use. Both NAB1 of l04_nab1 and NAB2 of
l07_nab2 mask this element, each with its own masked state, so the two
compete for the same occupied element and each one here is one NAB
withheld from the EGR1 reporter mask, the EGR1 gene mask and the NAB2
feedback. That is the only part of this file that is not a straight reuse
of the MPZ geometry.

What is shared, and what it costs elsewhere. Free SOX10 with the MPZ and
MAG sites and the MITF-PAX3 arm, nuclear EGR2 with those same elements
and the NAB2 feedback, NAB1 and NAB2 with their own promoters, SEC61
channels and ribosomes with every secretory cargo, COPII and exocyst
capacity downstream. Each keeps the one policy published with its owner;
the SOX10-occupied and dual-occupied states declared here have several
draws apiece, so their policies are published here with them.

Assumed. One SOX10, one EGR2 and one NAB per element, with the composite
order and all rates borrowed unchanged from the MPZ enhancer, since none
of the four papers reports an occupancy or a rate. Masking is complete
while held, an upper bound. The site cohort starts at zero: supply
0.001 U and compare gjb1_mrna, folded ER Cx32, surface mixed connexons
and MPZ maturation across an EGR2 pulse with NAB1 and NAB2 present and
absent. Illustrative, not a prediction. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_nab2 as n2, transcription as tx, translation as tr
from runs.contributions.l01_mpz import MpzEnhancer, MpzSite
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nab1 import nab1
from runs.contributions.l05_sox10 import free
from runs.contributions.l06_secretory import LuminalTransit, site as sec61
from runs.contributions.l07_egr2_nab2 import Egr2Nab2Mask
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ergic_connexin import beta1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Gjb1Site(MpzSite):
    source = (
        "PMID 11734543 for direct SOX10 regulation of the human nerve "
        "connexin 32 promoter and PMID 25974668 for glia-specific "
        "occupancy. Same borrowed 1/(U T) accessible capture and 2 T "
        "residence as the MPZ and MAG SOX10 contacts."
    )


class Gjb1Enhancer(MpzEnhancer):
    source = (
        "PMID 11734543 with PMID 16136673. Same composite order as the MPZ "
        "element, SOX10 first and EGR2 joining, with the same borrowed "
        "rates. No measured difference between these promoters is used."
    )


class Gjb1Mask(Egr2Nab2Mask):
    source = (
        "PMID 16136673 for the NAB requirement in peripheral myelination, "
        "with the l04_nab1 geometry: one NAB per occupied element, 1/(U T) "
        "binding and 2 T residence, SOX10 and EGR2 retained while masked."
    )


class Gjb1Output(MNTTemplate):
    source = "PMID 11734543, direction only. One GJB1 RNA per allocated completion, as for MPZ."


class Gjb1Entry(LuminalTransit):
    source = (
        "Cx32 is a four-pass membrane protein with no cleaved signal "
        "peptide, so borrow the SEC61 insertion of the MPZ chain and add "
        "no peptidase step. The product is the folded ER pool of "
        "l11_ergic_connexin, whose oligomerisation stays with that module."
    )


vacant, bound, dual, nab1_masked, nab2_masked = (cell.stock(nucleus, key, U) for key in (
    "gjb1_site", "gjb1_sox10", "gjb1_sox10_egr2",
    "gjb1_sox10_egr2_nab1", "gjb1_sox10_egr2_nab2",
))
message, inactive, busy = (cell.stock(cytosol, "gjb1_" + key, U)
                           for key in ("mrna", "inactive_mrna", "sec61_80s"))
# Free SOX10, nuclear EGR2, NAB1, NAB2, SEC61 channels, ribosomes and the
# folded ER pool each keep the one policy published with their owners. The
# SOX10-occupied state is drawn by its release and by EGR2 joining, and
# the dual state by its release and by both masks, so those two policies
# are published here with their declarations.
parts: tuple[Component, ...] = (
    Gjb1Site(free=free, vacant=vacant, bound=bound, opened=ac.opened,
             closed=ac.closed).named("l04b_gjb1_sox10_site"),
    Gjb1Enhancer(first=bound, second=egr2, pair=dual).named("l04b_gjb1_sox10_egr2_element"),
    Access(pool=bound).named("l04b_gjb1_sox10_access"),
    Access(pool=dual).named("l04b_gjb1_sox10_egr2_access"),
    Gjb1Mask(repressor=nab1, exposed=dual, masked=nab1_masked).named("l04b_gjb1_nab1_mask"),
    Gjb1Mask(repressor=n2.chain, exposed=dual, masked=nab2_masked).named("l04b_gjb1_nab2_mask"),
    Gjb1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=dual, message=message).named("l04b_gjb1_tx"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_gjb1_decay"),
    Gjb1Entry(template=message, channel=sec61, ribosome=tr.free, complex_=busy,
              lumen=beta1[0]).named("l04b_gjb1_entry"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, bound, dual, nab1_masked, nab2_masked, message, inactive, busy)
}
