"""Supply PPARA-induced apoA-I as the acceptor for ABCA1-exposed lipid.

R-HSA-1989754. PMID 9748239: in primary human hepatocytes fenofibric
acid raised apoA-I mRNA through a positive PPAR response element at
the human promoter A site. The rat element is nonfunctional and rat
transcription is repressed by Rev-erbalpha. That rat-specific
repression is not represented. Borrow direction only, with no fold
change. Select free NCOA1 as the one coactivator and pool MED1, NCOA2,
SMARCD3, TBL1X and TBL1XR1 as permissive. Constitutive hepatic apoA-I
output is not represented, so apoA-I is absent until induced. That
is a limit of this case and not a measured zero.

Each chain takes one ribosome and SEC61 site and one COPII slot.
P02647 has no N-glycan, so no OST step. PMID 10918065 (ABC1 expressed
in 293 cells) found phospholipid and cholesterol efflux to lipid-free
apoA-I and direct apoA-I binding to the transporter. Require surface
ABCA1 for the first PC capture and assume sterol follows, as for
apoA-II in l10_apoa2. ABCA1 and ABCB4 already spend ATP to expose the
PC taken here. One PC and one sterol per acceptor are tracer loading
events and not particle composition.

Compare a PPARA pulse with and without ABCA1. Follow outer PC left
for ATP8B2 return and apoA-II, surface cholesterol left for ABCG4 and
SCARB1, and loaded acceptor. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, l11_copii as coat
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_abca1 import active as abca1, outer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Apoa1Output(MNTTemplate):
    source = "PMID 9748239. Borrow MNT productive weight and rapid export per coactivated A site."


class Apoa1Entry(entry.LuminalTransit):
    source = (
        "P02647 is a soluble secreted protein without N-glycans. Pool "
        "targeting and signal removal with initiation as in l06_secretory. "
        "Assume 1 T unit capture and transit and a catalytic template. "
        "Propeptide removal outside the cell is not represented."
    )


class NascentLipidation(Component):
    source = (
        "PMID 10918065. Assume first PC capture needs surface ABCA1, at "
        "1/(U² T) with the transporter retained, then sterol at the "
        "apoA-II 1/(U T) scale from l10_apoa2. Loaded acceptor does not "
        "return. Mature HDL and its receptor effects are not counted."
    )
    acceptor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    addition = parameter(1 / (U * T), nonnegative=True)
    load_pc = cycle(rate=capture * acceptor * pc * transporter,
                    per_cycle=[move(1, acceptor, primed), spend(1, pc)], publish_extent=True)
    load_sterol = cycle(rate=addition * primed * sterol,
                        per_cycle=[move(1, primed, loaded), spend(1, sterol)], publish_extent=True)


site, bound, active = nuclear = tuple(cell.stock(nucleus, "apoa1_" + k, U) for k in (
    "a_site", "ppara_rxr", "ppara_ncoa1",
))
message, inactive, busy, er, coated, outbound, acceptor, primed, loaded = cyt = tuple(
    cell.stock(cytosol, k, U) for k in (
        "apoa1_mrna", "apoa1_inactive_mrna", "apoa1_sec61_80s", "apoa1_er", "apoa1_copii",
        "apoa1_outbound", "outside_lipid_poor_apoa1", "outside_apoa1_pc",
        "outside_apoa1_pc_cholesterol",
    )
)
parts: tuple[Component, ...] = (
    # Match the FABP1 PPRE and coactivator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04_apoa1_ppara_contact"),
    Access(pool=bound).named("l04_apoa1_ppara_access"),
    Coactivation(reader=ncoa1, free=bound, bound=active).named("l04_apoa1_coactivate"),
    Apoa1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=message).named("l04_apoa1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_apoa1_decay"),
    Apoa1Entry(template=message, channel=entry.site, ribosome=entry.free,
               complex_=busy, lumen=er).named("l04_apoa1_er_entry"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=coated, outbound=outbound,
                 arrived=acceptor).named("l04_apoa1_export"),
    NascentLipidation(acceptor=acceptor, primed=primed, loaded=loaded, pc=outer,
                      sterol=surface, transporter=abca1).named("l04_apoa1_lipidation"),
    # Enrichment in l08_nascent_hdl and LCAT in l08_lcat both draw the nascent particle.
    Access(pool=loaded).named("l04_apoa1_nascent_hdl_access"),
    # The PKA-marked ABCA1 cohort of l08b_abca1_pka runs the same
    # lipidation, so the lipid-poor acceptor and the primed particle each
    # have a second draw. Their one policy each belongs here.
    Access(pool=acceptor).named("l04_apoa1_lipid_poor_access"),
    Access(pool=primed).named("l04_apoa1_primed_access"),
)
# Assume the DHCR7 template scale of 0.001 U. Every other state starts empty.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
start[site] = 0.001 * U
