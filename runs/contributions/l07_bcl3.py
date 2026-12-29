"""Conditional p52-BCL3 activation on the existing CCND1 footprint.

P20749 PMID 11713278 reports direct cyclin D1 promoter activation
by BCL3 with p52 homodimers in human breast epithelial cell lines.
Select that coactivator mode for a permissive epithelial cohort.
Do not generalize to corepression at other loci. Assume mature
nuclear p52 chains, reversible pairing and BCL3 capture only after
promoter loading. Use the shared acetylated H3 site as a licensing
limit without claiming physical overlap with SP1.

At matched p52 vary nuclear BCL3 and follow template allocation,
LRPPRC-mediated export and cytosolic cyclin D1 delivery. Binding
without coactivation can withhold a promoter from other factors.
Both occupied states hold one acetyl mark and two p52 chains.
Only the active state holds BCL3. No extra site or export route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_hhex import incoming
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_taf1 import marked
from runs.nuclear_inventory import cell, nucleus


class P52Pair(GmncDimer):
    source = "Assume 1/(U T) pairing and 2 T residence for an isolated mature p52 cohort."


class BclContact(BAF45Binding):
    source = "PMID 11713278. Use SP3 1/(U T) binding and 2 T residence at both steps."


chain, dimer, factor, primed, active = states = tuple(cell.stock(nucleus, key, U) for key in (
    "mature_nfkb2_p52", "p52_homodimer", "nuclear_bcl3", "ccnd1_h3ac_p52", "ccnd1_h3ac_p52_bcl3",
))
parts: tuple[Component, ...] = (
    P52Pair(chain=chain, pair=dimer),
    BclContact(scaffold=marked, partner=dimer, assembled=primed).named("ccnd1_p52"),
    BclContact(scaffold=primed, partner=factor, assembled=active).named("ccnd1_bcl3"),
    RemodelerAccess(pool=dimer).named("p52_dimer_access"),
    RemodelerAccess(pool=primed).named("ccnd1_p52_access"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=incoming).named("ccnd1_bcl3_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
