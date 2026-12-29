"""AMPK phosphorylation changes ZNF692 repression at equal DNA affinity.

PMID 17097062 and Q9BU19 support S470-dependent PCK1 repression
without a binding deficit in the substitution assay. Select shared
alpha2-beta2-gamma1, with nuclear access as for PGC-1α and alpha2
as catalyst. Total liver PRKAA2 cannot specify this active trimer.
Permit marking in solution and on DNA with equal rates. Retain
the phosphate until free protein loss over this short pulse.

Use 0.001 U PCK1 locus with optional 0.1 U/T supply and compare
at matched ZNF692 with low or high active kinase. Follow the
existing PCK1 contribution to OAA depletion and PEP output.
Assume mutually exclusive TCF19 and ZNF692 occupancy for allocation.
Unmarked ZNF692 retains the free-state weight including PGC-1α
response. Count either ZNF692 state once per footprint and protein,
with one ATP spent per transition to the silencing state.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_pck1 as p, l07_prkaa2_pgc1 as a
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ArebpSite(NucleosomeContact):
    source = "Q9BU19. Assume 1/(U T) capture and 2 T residence for either state."


plain = cell.stock(nucleus, "free_znf692", U)
marked = cell.stock(nucleus, "free_znf692_ps470", U)
parts: tuple[Component, ...] = (
    synthesis(plain, 0 * U / T, source="Optional hepatic ZNF692 pulse."),
    *(degradation(s, 0.1 / T, source="Assume 10 T free nuclear lifetime.") for s in (plain, marked)),
    *(RemodelerAccess(pool=s).named("arebp_access_" + name) for name, s in
      (("free", plain), ("marked", marked), ("vacant", p.vacant), ("neutral", p.neutral))),
    ArebpSite(reader=plain, free=p.vacant, bound=p.neutral).named("arebp_bind"),
    ArebpSite(reader=marked, free=p.vacant, bound=p.silenced).named("arebp_p_bind"),
    *(a.AlphaTwoTransfer(kinase=a.active, client=x, marked=y, atp=a.atp_c, adp=a.adp_c,
                         signal=a.amp).named("arebp_mark_" + name)
      for name, x, y in (("free", plain, marked), ("bound", p.neutral, p.silenced))),
)
start: dict[Stock, Quantity] = {plain: 0 * U, marked: 0 * U}
