"""Let PPARA-induced G0S2 hold droplet ATGL inactive.

R-HSA-1989759. PMID 20110263 (HepG2 ChIP-chip with GW7647) names G0S2
among known PPARalpha targets whose promoter gained agonist-induced
PPARalpha binding. Borrow direction only, with no fold change. Select
free NCOA1 as the one coactivator and pool the other listed cofactors
as permissive.

PMID 20197052 reports G0S2 association with adipose triglyceride
lipase and inhibition of its triglyceride hydrolase activity, and
PMID 20676045 restates G0S2 as an ATGL inhibitor in lipid droplet
turnover. Assume one G0S2 per active PNPLA2 and complete inhibition
while bound. The evidence is from adipocytes and transfected cells,
so the hepatic strength of this contact is assumed.

Bound lipase leaves the active droplet pool that l05_pnpla2 reads, so
palmitate release, ACSL1 activation and the palmitoyl-CoA seen by CPT1
and PIGW fall. ABHD5 recovery in l03_abhd5 still acts on free lipase.
Held complexes retire at the active lipase rate with both proteins.
Compare a PPARA pulse at fixed triacylglycerol, ABHD5 and ACSL1.
Count one lipase and one G0S2 per held complex. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l05_pnpla2 import lipase
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LipaseHold(NucleosomeContact):
    source = (
        "PMID 20197052. Assume 1/(U T) capture at the droplet and 2 T "
        "residence, for lack of a measured affinity usable in U."
    )


g0s2, held, engaged = states = tuple(cell.stock(cytosol, k, U) for k in (
    "droplet_free_g0s2", "droplet_pnpla2_g0s2", "g0s2_ribosomes",
))
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("g0s2", ncoa1)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=g0s2).named("l04_translate_g0s2"),
    # Translation is the only source. Lifetimes are assumed.
    degradation(g0s2, 0.1 / T, source="Assume 10 T free lifetime, matching droplet PNPLA2."),
    degradation(held, 0.1 / T, source="Match active PNPLA2 retirement in the held state."),
    Access(pool=g0s2).named("l04_g0s2_access"),
    Access(pool=held).named("l04_pnpla2_g0s2_access"),
    LipaseHold(reader=g0s2, free=lipase, bound=held).named("l04_g0s2_pnpla2_hold"),
)
start.update({s: 0 * U for s in states})
