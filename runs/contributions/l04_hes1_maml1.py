"""The MAML1 NOTCH1 coactivator complex occupies the HES1 promoter.

Reactome R-HSA-4396347 (release 99, nucleoplasm): the NICD1:RBPJ:MAML
complex binds the HES1 promoter. Jarriault et al. 1995 (Nature
377:355, PMID 7566092), reporter assays in cultured mammalian cells:
activated Notch1 raises HES-1 promoter activity through its RBP-J
sites. No occupancy or rate was measured there.

Already present. l07_maml2 and l07_maml3 bind MAML2 and MAML3
ternaries to the shared HES1 template (l04_hes5) and own export,
decay, translation and HES1 self-repression. The MAML1 ternary of
l05_notch3 could dock only at NOTCH3. This file adds that missing
contact, so the same NICD1:RBPJ:MAML1 units now divide between the
NOTCH3 and HES1 promoters.

What changes. Bound HES1 promoters add nuclear HES1 RNA, which the
MAML2 route exports and translates. More MAML1 ternary raises HES1
chains, HES1 dimers and self-occupied promoters, and withdraws
ternary from NOTCH3 for each residence. Vacant HES1 sites are shared
with HES5, PTOV1/RBPJ, BEND6, L3MBTL3, ZNF675 and HES1 itself.
Include each bound unit once in NICD1, RBPJ, MAML1 and HES1
promoter totals.

Assumed. MAML1 gives the MAML2 increment, twice basal weight while
bound (l07_maml2, PMC135662 as used there). Contact rates are
borrowed from the same file. MAMLD1 (Q13495), listed among the
alternatives, is not resolved here and is unknown, not zero. The
input stays conditional on released NICD1 and available MAML1, both
zero by default. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_hes5 as hes, l05_notch3 as n, transcription as tx
from runs.contributions.l07_maml2 import HesContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CanonicalHesContact(HesContact):
    source = (
        "R-HSA-4396347, PMID 7566092. One MAML1 ternary per effective "
        "HES1 promoter. Borrow the 1/(U T) binding and 2 T residence "
        "l07_maml2 uses for the MAML2 ternary. Leaving returns the "
        "intact ternary and a vacant promoter."
    )


class CanonicalHesInduction(Component):
    source = (
        "PMID 7566092, direction only. Assume the l07_maml2 weight, "
        "twice basal while ternary-bound. RNA joins the shared nuclear "
        "HES1 pool, whose single export belongs to l07_maml2."
    )
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    produce = flow(source=external("implicit_nucleotides"), target=rna,
                   rate=2 * ac.elongation.turnover * productive * ac.recruitable.of(bound, opened, closed)
                   / (actb + aldh2 + 1 * U), publish_total=True)


bound = cell.stock(nucleus, "hes1_nicd1_rbpj_maml1", U)
# The ternary and the vacant promoter already have their one sharing
# policy each, in l05_notch3 and l07_ptov1. None is added here.
parts: tuple[Component, ...] = (
    CanonicalHesContact(scaffold=hes.empty, partner=n.complexed, assembled=bound).named("l04_hes1_maml1"),
    # Ternary release and the HIF1A dock of l07_hif1a_notch_hes1 both
    # draw the bound promoter. Its one policy sits here with the owner.
    RemodelerAccess(pool=bound).named("l04_hes1_maml1_bound_access"),
    CanonicalHesInduction(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                          actb=tx.actb_available, aldh2=tx.aldh2_available,
                          rna=hes.rna).named("l04_hes1_maml1_induction"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
