"""Add PPARA-induced ABCB4 as a second outward PC carrier.

R-HSA-1989762. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex, which includes TBL1X and TBL1XR1. Its reference,
PMID 19710929, profiled Wy14643-treated primary human and mouse
hepatocytes. Borrow direction only, with no fold change. PMID 14980219
motivates the TBL1X-TBL1XR1 set as the exchange step required before
receptor-dependent output. Select it as the one coactivating contact
and pool MED1, NCOA1, NCOA2 and SMARCD3 as permissive.

PMID 8898203 (MDR3 expressed in LLC-PK1 cells) found energy-dependent,
PC-specific outward translocation. UniProt P21439 describes a
canalicular PC floppase. Use the existing ATP8B2-accessible PC
leaflets as the surface cohort. Bile salt extraction of outer PC is
not represented, so the product stays in the outer leaflet.

A PPARA pulse now takes the TBL1X-TBL1XR1 set from the Wnt site in
l09_tbl1xr1, SEC61 sites, ribosomes and COPII slots from other cargo,
and inner PC and ATP from ABCA1. Compare outer PC and ATP use with
and without receptor at fixed ABCA1 and ATP8B2. Hepatocyte totals and
half-lives for TBL1XR1 (PMIDs 35579278, 29449567) do not set the
promoter-competent set or a residence in T, and are not used.
ABCB4 is absent until induced. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, l11_copii as coat
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_atp8b2 import inner, outer
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l09_abca1 import OutwardPC
from runs.contributions.l09_tbl1xr1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Abcb4Output(MNTTemplate):
    source = "R-HSA-1989762. Borrow MNT productive weight and rapid export per coactivated gene."


class Abcb4Insertion(entry.LuminalTransit):
    source = (
        "ER membrane cargo. Pool targeting with initiation as for ABCA1 "
        "in l04_mir144. Assume 1 T unit capture and transit, one 80S and "
        "one SEC61 per chain, and a catalytic template."
    )


class CanalicularPC(OutwardPC):
    source = (
        "PMID 8898203 and UniProt P21439. Assume one ATP hydrolyzed per "
        "PC and the ABCA1 1/(U² T) low-load hazard at unit ATP and "
        "carrier. Water and protons buffered. Inner plus outer PC is "
        "unchanged by this step."
    )


site, bound, active = nuclear = tuple(cell.stock(nucleus, "abcb4_" + k, U) for k in (
    "ppre", "ppara_rxr", "ppara_tbl1",
))
message, inactive, busy, er, coated, outbound = cyt = tuple(
    cell.stock(cytosol, "abcb4_" + k, U) for k in (
        "induced_mrna", "inactive_mrna", "sec61_80s", "er", "copii", "outbound",
    )
)
abcb4 = cell.stock(cytosol, "surface_active_abcb4", U)
parts: tuple[Component, ...] = (
    # Match the FABP1 PPRE and coactivator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04_abcb4_ppara_contact"),
    Access(pool=bound).named("l04_abcb4_ppara_access"),
    Coactivation(reader=adaptor, free=bound, bound=active).named("l04_abcb4_tbl1_exchange"),
    Abcb4Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=message).named("l04_abcb4_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_abcb4_decay"),
    Abcb4Insertion(template=message, channel=entry.site, ribosome=entry.free,
                   complex_=busy, lumen=er).named("l04_abcb4_start"),
    # Assume rapid Golgi to surface transfer after COPII transit, as for ABCA1.
    coat.Budding(cargo=er, capacity=coat.free, loaded=coated, outbound=outbound,
                 arrived=abcb4).named("l04_abcb4_surface_delivery"),
    CanalicularPC(active=abcb4, inner=inner, outer=outer, atp=atp_c, adp=adp_c,
                  pi=phosphate_c).named("l04_abcb4_pc_flop"),
    # Explicit insertion is the only source. Borrow the 20 T surface lifetime of ABCA1.
    degradation(abcb4, 0.05 / T, source="Assume the 20 T surface lifetime used for ABCA1."),
)
# Assume the DHCR7 template scale of 0.001 U. Every other state starts empty.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt, abcb4)}
start[site] = 0.001 * U
