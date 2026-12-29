"""R-HSA-9979302. The MAML3 arm of NOTCH1-stimulated HEY1 transcription.

Harrington 2008 (PMID 17692341, human umbilical vein endothelial
cells) reports that Dll4 signalling changes several angiogenic
pathways and lowers VEGFR2. The abstract does not name HEY1 or a
coactivator. Reactome lists MAML2, MAML3 and MAMLD1 as regulators of
this event. Wu 2002 (PMC135662, HES1 reporter and ankyrin binding)
finds MAML3 a poor coactivator of NOTCH1 beside MAML1 and MAML2.

Already present for two arms. l04_hey1_notch docks the MAML1 and
MAML2 ternaries on the HEY1 promoter of l04_nfix and left MAML3
unknown. Resolve that one arm. The NICD1:RBPJ:MAML3 ternary of
l07_maml3 docks on a vacant HEY1 promoter and gives it the same
weak increment it gives HES1, 1.2 times basal against 2. The weak
weight is transferred from the HES1 reporter. It is not measured
at HEY1.

A MAML3 ternary can therefore hold a HEY1 promoter that a stronger
ternary would have used, as at HES1. Each residence also withdraws
one MAML3 ternary from HES1 and from RUNX3 capture. The RNA joins
the nuclear HEY1 pool that l04_hey1_kdr exports and translates, so
HEY1 held on Sp1-occupied KDR promoters and the KDR message follow.
MAMLD1 has no stock and stays unknown, not zero.

Conditional on released NICD1 and a MAML3 pulse, both zero by
default. At matched NICD1 and MAML2 compare HEY1 RNA with and
without MAML3. Count each bound promoter once in NICD1, RBPJ, MAML3
and HEY1 promoter totals. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_nfix as hey, l07_maml2 as m, l07_maml3 as three, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class WeakHeyContact(m.HesContact):
    source = (
        "R-HSA-9979302 regulator list. One ternary per effective HEY1 "
        "promoter. Borrow the 1/(U T) binding and 2 T residence used "
        "at NOTCH3 and HES1. Leaving returns the intact ternary."
    )


class WeakHeyInduction(three.WeakHesInduction):
    source = (
        "PMC135662, direction only. Borrow the l07_maml3 weight of 1.2 "
        "times basal per bound promoter, one fifth of the MAML2 increment."
    )


with_maml3 = cell.stock(nucleus, "hey1_nicd1_rbpj_maml3", U)
# The ternary and the vacant promoter keep their one policy each, in
# l07_maml3 and l04_nfix. The bound state is drawn only by its release.
parts: tuple[Component, ...] = (
    WeakHeyContact(scaffold=hey.vacant, partner=three.assembled,
                   assembled=with_maml3).named("l07b_hey1_maml3_contact"),
    WeakHeyInduction(bound=with_maml3, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                     actb=tx.actb_available, aldh2=tx.aldh2_available,
                     rna=hey.rna).named("l07b_hey1_maml3_induction"),
)
start: dict[Stock, Quantity] = {with_maml3: 0 * U}
