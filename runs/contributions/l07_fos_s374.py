"""EGF is upstream of nuclear ERK2, which can mark c-Fos S374.

PMID 26725323 supports reduced KDM2B recognition after EGF-induced
S374 phosphorylation. PMC193921 supports direct ERK2 transfer to
c-Fos. Select shared nuclear active ERK2 downstream of the existing
cascade. No ligand catalysis, second MAPK supply, or assignment of
all ERK activity to EGF. Compare a short post-signal window with
matched FOS delivery and low or high nuclear active ERK2.

Approximate the protection by fourfold slower total free loss,
without identifying the effective loss with chromatin KDM2B.
Assume no phosphate removal before loss during this pulse. Retain
the same AP-1 assembly, SUMO2 sensitivity and TCF-assisted CCND1
activity as unmarked dimers. Count one ATP per marked c-Fos, one
P through every marked state and into untracked degradation products.
Bound JUN and beta-catenin return on dissociation. Excess occupancy
can take JUN from Fra-1 even at unchanged promoter activation weight.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_fos_sumo as ap, transcription as tx
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l12_dusp1 import marked as erk2
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class FosS374(CadherinTailTransfer):
    source = "PMC193921. Borrow 1/(U T) transfer with 1 U ATP midpoint. Rapid nucleotide exchange."


free, pair, tagged, engaged, reduced = (
    cell.stock(nucleus, "fos_s374_" + state, U)
    for state in ("free", "jun", "jun_sumo2", "jun_ccnd1", "jun_sumo2_ccnd1")
)
parts: tuple[Component, ...] = (
    FosS374(kinase=erk2, before=ap.free, after=free, atp=atp_c, adp=adp_c),
    degradation(free, 0.0625 / T, source="PMID 26725323. Illustrative 16 T lifetime versus 4 T unmarked."),
    ap.NucleosomeContact(reader=ap.jun, free=free, bound=pair).named("fos_s374_jun"),
    ap.FosTag(loaded=ap.two.charged, spent=ap.two.free, reader=pair, modified=tagged).named("fos_s374_tag"),
    ap.FosEdit(protease=ap.two.senp6, tagged=tagged, plain=pair, sumo=ap.two.mature).named("fos_s374_edit"),
    *(ap.RemodelerAccess(pool=s).named("fos_s374_access_" + label)
      for label, s in (("free", free), ("pair", pair), ("tagged", tagged))),
)
for label, factor, occupied, weight in (("plain", pair, engaged, 1), ("sumo2", tagged, reduced, 0.5)):
    parts += (
        ap.NucleosomeContact(reader=factor, free=ap.template, bound=occupied).named("ccnd1_s374_" + label),
        ap.FosCompletion(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                         available=occupied, message=ap.cc.incoming, weight=weight).named("ccnd1_s374_tx_" + label),
    )
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, tagged, engaged, reduced)}
