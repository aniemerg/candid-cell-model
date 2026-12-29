"""Add PPARA input and heme-shortened lifetime to the ALAS1 message.

R-HSA-1592238. PMID 19710929 (primary human hepatocytes, Wy14643)
reports ALAS1 among genes induced by PPARalpha in human and not in
mouse cells. Borrow direction only, with no fold change. Use one
PPARA element separate from the NRF1 and PGC-1 beta promoter unit in
l03_alas1_promoter, and assume the two act independently. Select the
existing Mediator core as the MED1-dependent coactivating contact
and pool NCOA1, NCOA2 and SMARCD3 as permissive. Hepatocyte MED1
totals (PMID 35579278) do not set the promoter-competent core.

PMID 18719978 (human hepatocytes) found that heme lowered ALAS1 mRNA
by about half through a shorter mRNA half-life, lowered mature
mitochondrial protein and raised the cytosolic precursor. Map the
measured halving to a doubling of the existing message inactivation
at saturating heme. The 1 U midpoint on accessible cytosolic heme is
assumed, matching the import block. Precursor build-up already follows
from that block. PMID 11267664 start-site and splice variants are
pooled into one message.

Induced output joins the existing ALAS1 message, so translation,
heme-gated import, ALA synthesis and heme-dependent protease loss are
unchanged. Compare a PPARA pulse with and without heme. Follow
Mediator core left for docking, message, precursor, matrix ALAS1 and
ALA. Implemented without a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l03_alas1_promoter as target, transcription as tx, translation as tr
from runs.contributions.l03_gower import heme
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mediator_pic import med
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.nuclear_inventory import cell, nucleus


class AlasPparaOutput(MNTTemplate):
    source = (
        "PMID 19710929. Borrow MNT productive weight and rapid export per "
        "coactivated element. Decay and translation stay in l03_alas1_promoter."
    )


class HemeDestabilization(Component):
    source = (
        "PMID 18719978. About half the ALAS1 mRNA remained after heme, "
        "through a shorter half-life. Double the existing inactivation at "
        "saturating heme. Assume a 1 U midpoint on accessible cytosolic heme."
    )
    decay: Flow = reads_flow(U / T)
    heme: Stock = reads_amount(U)
    hasten = control(target=decay, replace=decay.baseline * (1 + heme / (1 * U + heme)))


site, bound, active = nuclear = tuple(cell.stock(nucleus, "alas1_" + k, U) for k in (
    "ppre", "ppara_rxr", "ppara_med1",
))
# One owner for message loss. Heme scales it and adds no second decay.
decay, = (p for p in target.parts if isinstance(p, tr.MessageDecay))
parts: tuple[Component, ...] = (
    # Match the ACSL1 PPRE and Mediator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04_alas1_ppara_contact"),
    Access(pool=bound).named("l04_alas1_ppara_access"),
    Coactivation(reader=med.core, free=bound, bound=active).named("l04_alas1_med1"),
    AlasPparaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=active, message=target.message).named("l04_alas1_ppara_output"),
    HemeDestabilization(decay=decay.inactivate, heme=heme).named("l04_alas1_heme_mrna_loss"),
)
# Assume the DHCR7 template scale of 0.001 U. Occupied states start empty.
start: dict[Stock, Quantity] = {site: 0.001 * U, bound: 0 * U, active: 0 * U}
