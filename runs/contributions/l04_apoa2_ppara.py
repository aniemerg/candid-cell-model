"""Supply the existing apoA-II acceptor from a PPARA-responsive J site.

R-HSA-1989776. PMID 7635967: fenofibric acid raised apoA-II mRNA to
450% of control in primary human hepatocytes and 250% in HepG2 cells,
followed by more apoA-II secretion, through an element in the J site
of the human promoter. PMID 19710929 (primary human hepatocytes,
Wy14643) is the event reference. Use the measured 4.5-fold as the
ratio of a coactivated site to an unoccupied one, giving a basal
weight of 1/4.5. Mapping an mRNA ratio at one agonist dose to a
per-site ratio is an assumption.

Select the existing Mediator core as the MED1-dependent contact and
pool NCOA1, NCOA2, SMARCD3, TBL1X and TBL1XR1 as permissive. The
J-site template starts absent so that this hepatic route is optional.
Supply it for a hepatic comparison.

Each chain takes one ribosome and SEC61 site. Two chains pair into
the disulfide-linked dimer of P02652 before one COPII slot. Assume
rapid pairing at 1/(U T). No N-glycan step. Secreted dimers join
the lipid-poor pool that l10_apoa2 previously received only as a
pulse, so outer PC and surface cholesterol capture now respond to
PPARA. Compare a PPARA pulse at fixed template, ABCA1 and ATP8B2.
Count two chains per dimer in every later state. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, l11_copii as coat
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mediator_pic import med
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_apoa2 import empty as secreted
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Apoa2Transcript(Component):
    source = (
        "PMID 7635967, primary human hepatocytes. Basal weight 1/4.5 for a "
        "site without coactivated PPARA. Borrow the MNT productive Pol II "
        "share and rapid export. No extra polymerase."
    )
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    coactivated: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    basal = parameter(0.22, within=(0, 1))
    transcript = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * pol * (coactivated + basal * (vacant + occupied))
                      / (1 * U + actb + aldh2), publish_total=True)


class Apoa2Entry(entry.LuminalTransit):
    source = (
        "P02652 is a soluble secreted protein. Pool targeting and signal "
        "removal with initiation as in l06_secretory. Assume 1 T unit "
        "capture and transit and a catalytic template."
    )


class ChainPairing(Component):
    source = "P02652 disulfide-linked homodimer. Assume one dimer per T at 1 U ER chains."
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=pairing * chain * chain, per_cycle=[spend(2, chain), form(1, pair)],
                 publish_extent=True)


site, bound, active = nuclear = tuple(cell.stock(nucleus, "apoa2_" + k, U) for k in (
    "j_site", "ppara_rxr", "ppara_med1",
))
message, inactive, busy, chain, pair, coated, outbound = cyt = tuple(
    cell.stock(cytosol, "apoa2_" + k, U) for k in (
        "mrna", "inactive_mrna", "sec61_80s", "er_chain", "er_dimer", "copii", "outbound",
    )
)
parts: tuple[Component, ...] = (
    # Match the ACSL1 PPRE and Mediator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04_apoa2_ppara_contact"),
    Access(pool=bound).named("l04_apoa2_ppara_access"),
    Coactivation(reader=med.core, free=bound, bound=active).named("l04_apoa2_med1"),
    Apoa2Transcript(vacant=site, occupied=bound, coactivated=active, pol=ac.productive,
                    actb=tx.actb_available, aldh2=tx.aldh2_available,
                    message=message).named("l04_apoa2_transcript"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_apoa2_decay"),
    Apoa2Entry(template=message, channel=entry.site, ribosome=entry.free,
               complex_=busy, lumen=chain).named("l04_apoa2_er_entry"),
    ChainPairing(chain=chain, pair=pair).named("l04_apoa2_pairing"),
    coat.Budding(cargo=pair, capacity=coat.free, loaded=coated, outbound=outbound,
                 arrived=secreted).named("l04_apoa2_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
