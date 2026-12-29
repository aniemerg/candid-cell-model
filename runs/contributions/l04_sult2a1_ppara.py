"""Make hepatic SULT2A1 from a PPARA-responsive distal element.

R-HSA-1989775. PMID 15635043: in primary cultured human hepatocytes a
PPARalpha-activating concentration of ciprofibrate raised SULT2A1
mRNA, immunoreactive protein and enzyme activity about twofold, and
reporter, mutagenesis and mobility shift studies placed a distal
response element at -5949 to -5929. PMID 20110263 (HepG2 ChIP-chip
with GW7647) lists SULT2A1 among targets with agonist-induced
PPARalpha binding. Use the measured twofold as the ratio of a
coactivated element to an unoccupied one, a basal weight of 0.5.
Mapping one agonist dose to a per-site ratio is an assumption.

Select free NCOA1 as the one coactivator and pool the other listed
cofactors as permissive. l10_sult2a1 had only a finite enzyme cohort
and its loss. Translation here is the one source, so mRNA and enzyme
follow the same ratio as measured. The template starts absent so
that this hepatic route stays optional. Supply it for a hepatic
comparison.

New enzyme joins the active pool that sulfates glycolithocholate,
chenodeoxycholate and taurolithocholate, each transfer turning one
PAPS into PAP. Compare a PPARA pulse at fixed template, PAPS and
bile salt. Follow conjugates, PAPS left for SULT2B1 and BPNT1 demand.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.contributions.l10_sult2a1 import active as enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SultTranscript(Component):
    source = (
        "PMID 15635043, primary human hepatocytes. Basal weight 0.5 for an "
        "element without coactivated PPARA. Borrow the MNT productive "
        "Pol II share and rapid export. No extra polymerase."
    )
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    coactivated: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    basal = parameter(0.5, within=(0, 1))
    transcript = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * pol * (coactivated + basal * (vacant + occupied))
                      / (1 * U + actb + aldh2), publish_total=True)


site, bound, active = nuclear = tuple(cell.stock(nucleus, "sult2a1_" + k, U) for k in (
    "distal_ppre", "ppara_rxr", "ppara_ncoa1",
))
message, inactive, engaged = cyt = tuple(cell.stock(cytosol, "sult2a1_" + k, U) for k in (
    "mrna", "inactive_mrna", "ribosomes",
))
parts: tuple[Component, ...] = (
    # Match the FABP1 PPRE and coactivator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04_sult2a1_ppara_contact"),
    Access(pool=bound).named("l04_sult2a1_ppara_access"),
    Coactivation(reader=ncoa1, free=bound, bound=active).named("l04_sult2a1_coactivate"),
    SultTranscript(vacant=site, occupied=bound, coactivated=active, pol=ac.productive,
                   actb=tx.actb_available, aldh2=tx.aldh2_available,
                   message=message).named("l04_sult2a1_transcript"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_sult2a1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=enzyme).named("l04_translate_sult2a1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
