"""An optional two-kinase ATF2 cohort competes for histone acetyl donor.

R-HSA-3318415 and PMID 10821277 report H2B and H4 acetylation in
vitro and enhanced HAT activity with phosphorylation. H2BK12 and H4K8
are representative acceptors for these histones, with site identity
unresolved. Model only the induced increment. Acetyl-CoA used here
is unavailable to the existing CREBBP K18 route and YEATS4 recruitment.

PMID 19647037 reports sequential Thr71 and Thr69 phosphorylation in
JNK-deficient embryonic fibroblasts. Borrow this specific ordering
only for a supplied ERK/p38-responsive cohort. Assume rapid nuclear
access for shared p38, and couple the doubly marked form to HAT
activity provisionally. Each completed activation costs two ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l05_pcaf989 import h4, h4ac
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_cbptails import k12, k12ac
from runs.contributions.l07_k18 import K18Writing, donor, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dusp1 import marked as erk
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Atf2Phosphorylation(CadherinTailTransfer):
    source = "PMID 19647037. Reuse CK2 illustrative unit-kinase 1/T ceiling and 1 U ATP scale."


class Atf2Transfer(K18Writing):
    source = "PMID 10821277. Assume equal dilute activity on both targets at EP300 0.3/(U² T)."


free = cell.stock(nucleus, "atf2_available", U)
primed = cell.stock(nucleus, "atf2_p71", U)
active = cell.stock(nucleus, "atf2_p69_p71", U)
parts: tuple[Component, ...] = (
    Atf2Phosphorylation(kinase=erk, before=free, after=primed, atp=atp_c, adp=adp_c).named("atf2_erk"),
    Atf2Phosphorylation(kinase=p38, before=primed, after=active, atp=atp_c, adp=adp_c).named("atf2_p38"),
    *(Atf2Transfer(enzyme=active, acceptor=site, marked=product, donor=donor, coa=coa)
      .named("atf2_" + label) for label, site, product in (("h2b", k12, k12ac), ("h4", h4, h4ac))),
    synthesis(free, 0 * U / T, source="Conditional ATF2 pulse, no ongoing input."),
    *(degradation(s, 0.1 / T, source="Assume 10 T lifetime across ATF2 states, phosphate in fragments.")
      for s in (free, primed, active)),
    RemodelerAccess(pool=free).named("atf2_access"),
    RemodelerAccess(pool=primed).named("atf2_primed_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, primed, active)}
