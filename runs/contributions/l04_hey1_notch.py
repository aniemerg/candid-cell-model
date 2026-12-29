"""NOTCH1 coactivator complexes occupy and induce the HEY1 promoter.

Reactome R-HSA-9979248 (release 99, nucleoplasm): NICD1:RBPJ:MAML
binds the HEY1 gene, before NOTCH1-stimulated HEY1 transcription
(R-HSA-9979302). Maier and Gessler 2000 (Biochem Biophys Res Commun
275:652, PMID 10964718), cotransfection reporters: activated forms
of all four mammalian Notch receptors raise mouse Hey1 promoter
activity through two functional RBP-J sites, in a region conserved
in human. The abstract gives no fold change, occupancy or rate.

Already present. The HEY1 template of l04_nfix made basal RNA from
vacant sites and was only ever blocked, by NFI, ATXN1:RBPJ or
PTOV1:RBPJ. No activating state existed. This file lets the MAML1
ternary of l05_notch3 and the MAML2 ternary of l07_maml2 dock there.

What limits, and who sees it. Ternary is the scarce partner: it needs
released NICD1, RBPJ switched from its repressive pool and a MAML, and
the same units also serve the NOTCH3 and HES1 promoters. Each HEY1
residence withdraws one from those. Bound sites add nuclear HEY1 RNA,
which l04_hey1_kdr exports and translates. The HEY1 formed there holds
Sp1-occupied KDR promoters, so less KDR message reaches translation
and the immature VEGFR2 pool. Include each bound unit once in NICD1,
RBPJ, MAML and HEY1 promoter totals.

Assumed. The two RBP-J sites act as one footprint with one ternary.
Twice basal weight while bound, as for NOTCH3 and HES1, with equal
MAML1 and MAML2 effect. MAML3 and MAMLD1 are not resolved here and
are unknown, not zero. Input stays conditional on released NICD1
and a MAML, zero by default. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_nfix as hey, l05_notch3 as n, l07_maml2 as m, transcription as tx
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.nuclear_inventory import cell, nucleus


class HeyContact(m.HesContact):
    source = (
        "R-HSA-9979248, PMID 10964718. One ternary per effective HEY1 "
        "promoter. Borrow the 1/(U T) binding and 2 T residence used "
        "at NOTCH3 and HES1. Leaving returns the intact ternary."
    )


class HeyInduction(OccupiedCadherin):
    source = (
        "PMID 10964718, direction only. Assume twice basal weight per "
        "ternary-bound promoter, the l07_cdh1 value NOTCH3 also uses. "
        "RNA joins the nuclear HEY1 pool exported by l04_hey1_kdr."
    )


with_maml1, with_maml2 = bound = tuple(cell.stock(nucleus, key, U) for key in (
    "hey1_nicd1_rbpj_maml1", "hey1_nicd1_rbpj_maml2",
))
# Both ternaries and the vacant promoter keep their one sharing policy
# each, in l05_notch3, l07_maml2 and l04_nfix. None is added here.
parts: tuple[Component, ...] = tuple(part for label, ternary, occupied in (
    ("maml1", n.complexed, with_maml1), ("maml2", m.assembled, with_maml2),
) for part in (
    HeyContact(scaffold=hey.vacant, partner=ternary, assembled=occupied).named(f"l04_hey1_{label}_contact"),
    HeyInduction(bound=occupied, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                 actb=tx.actb_available, aldh2=tx.aldh2_available,
                 rna=hey.rna).named(f"l04_hey1_{label}_induction"),
))
start: dict[Stock, Quantity] = {s: 0 * U for s in bound}
