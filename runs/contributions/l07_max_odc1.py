"""MAX partner exchange controls the inducible fraction of ODC1.

P61244 PMID 14749372 reports Mnt-Max occupancy of Odc E-boxes in
quiescent cells and replacement by Myc-Max. Select MYC in the family
pool. In a responsive human cohort represent two equivalent elements
per locus, each with half the activation weight. Assume competition
by exchange after dissociation and no positive increment from vacant
or MNT-bound sites. No active eviction or fitted induction ratio.

At fixed MAX vary MYC and MNT with 0.002 U accessible elements.
Follow MNT autorepression, MIR9-3 and putrescine formation. Count
one MAX per occupied element. Two newly translated chains become
one additional PLP-loaded dimer. l10_odc1 alone owns basal dimer
supply, active loss and catalysis. Do not include the inducible
fraction in the background replacement flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, transcription as tx, translation as tr
from runs.contributions.l05_mir93_locus import dimer
from runs.contributions.l07_gmnc import MulticilinPairing
from runs.contributions.l07_ncl_myc import NclOccupancy
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_odc1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class OdcTemplate(Component):
    source = "Borrow MNT Pol II completion with rapid export and linear half-weight per MYC contact."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * productive * (0.5 * sites) / (actb + aldh2 + 1 * U),
                      publish_total=True)


class OdcPair(MulticilinPairing):
    source = "PMID 10623504. Assume rapid PLP loading and 1/(U T) pairing before dimer retirement."


vacant, blocked, induced = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "odc1_ebox", "odc1_mnt_max", "odc1_myc_max",
))
message, inactive, busy, chain = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "odc1_mrna", "odc1_inactive", "odc1_ribosomes", "induced_odc1_chain",
))
parts: tuple[Component, ...] = (
    NclOccupancy(reader=mnt.dimer, free=vacant, bound=blocked).named("odc1_mnt"),
    NclOccupancy(reader=dimer, free=vacant, bound=induced).named("odc1_myc"),
    RemodelerAccess(pool=vacant).named("odc1_ebox_access"),
    OdcTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                sites=induced, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("odc1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_odc1"),
    OdcPair(chain=chain, pair=active),
    RemodelerAccess(pool=chain).named("odc1_chain_access"),
    degradation(chain, 0.2 / T, source="Borrow 5 T dimer lifetime for free induced chains."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
