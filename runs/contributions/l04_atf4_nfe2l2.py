"""ATF4 pairs with NFE2L2, holding back the factor that drives its own gene.

Complex Portal CPX-6570, the bZIP transcription factor complex
ATF4-NFE2L2, one copy of each (ECO:0000353), with Reinke et al. 2013
(Science 340:730, PMID 23661758) as the read reference: it mapped
networks of bZIP protein-protein interactions and is the same survey
behind the ATF2 and ATF4 dimers with FOS. The pairing of the coiled
coils is what it supports, not a promoter or a cellular affinity.

Why this one closes a loop. l06_atf4_nfe2l2 drives the ATF4 message
from an antioxidant response element that NFE2L2 with MAFK occupies,
and translates it into the ATF4 factor. So NFE2L2 makes ATF4, and this
dimer takes NFE2L2 back out of circulation: the product of the element
sequesters the factor that works it. The two partners are both
cytosol-indexed here, so the dimer is placed in the cytosol and no
transport step is needed, unlike the c-Fos dimers of l04_atf2_fos and
l04_atf4_fos.

Reused stocks. Available NFE2L2 is the pool of l09_keap1, which KEAP1
engagement, the CACUL1 pause and the p300 acetylation of l07_chd6 draw
on; it had no allocation policy despite those spenders, so its one
policy is added in its owner's file with this change. ATF4 is the
translated factor of l06_atf4_nfe2l2, which the ASNS induction there
reads and the c-Fos dimer of l04_atf4_fos spends.

Model. One ATF4 and one NFE2L2 form a reversible dimer and both return
on release. No promoter is given to it.

Which partner limits, and what sees it. Both are conditional: NFE2L2
accumulates only when KEAP1 stops handing it to the ligase, and ATF4
only once its element has run, so in a resting cell neither is present
and nothing forms. Under oxidative stress NFE2L2 rises first and ATF4
follows, so ATF4 limits early and the dimer grows as its own supply
does. What sees it: every NFE2L2 held is one not available for KEAP1
capture and degradation, one not acetylated by p300 for the NQO1
route of l07_chd6, and one fewer able to occupy the ATF4 element, so
the dimer damps the element that made it. On the other side, ATF4 held
here is ATF4 not inducing ASNS and not pairing with c-Fos. Sum the
free and paired states on both sides.

Assumed. A 1:1 dimer, the Complex Portal stoichiometry, with the
1/(U T) encounter and 2 T residence borrowed from l04_atf2_fos. The
MAFK-bound form of NFE2L2 is not drawn on, only the free factor, so
the damping acts on the supply of occupancy rather than stripping an
occupied element. Array interactions need not hold at cellular
concentrations, so this is a plausible competitor and not a
quantified one. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_atf2_fos import BzipPairing
from runs.contributions.l06_atf4_nfe2l2 import factor as atf4
from runs.contributions.l09_keap1 import factor as nfe2l2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Atf4NrfPairing(BzipPairing):
    source = (
        "CPX-6570; PMID 23661758: ATF4 and NFE2L2 pair as bZIP coiled "
        "coils in the interaction network. One of each per dimer. Rates "
        "borrowed whole from l04_atf2_fos; no cellular affinity is known."
    )


pair = cell.stock(cytosol, "atf4_nfe2l2", U)
# ATF4 keeps its handling in l06_atf4_nfe2l2. Available NFE2L2 gains a
# further spender here, so its one policy is added in its owner's file,
# l09_keap1. The dimer is drawn only by its own release.
parts: tuple[Component, ...] = (
    Atf4NrfPairing(reader=atf4, free=nfe2l2, bound=pair).named("l04_atf4_nfe2l2_pairing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
