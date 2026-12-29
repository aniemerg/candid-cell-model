"""PMID 20059953 supports RP58 repression of Id2 during mouse
myogenesis. Apply to an optional human myoblast template. Assume
nuclear ID2 sequesters HEB beta as a non-DNA-binding pair, borrowing
the E protein antagonism seen in mouse lymphocytes (PMC5512722).
Compare MYOG transcription as ZBTB18 varies at fixed 0.001 U promoter
weight and MYOD1 input. Count blocked with free locus, one HEB in
every ID2 pair, one export pair per loaded message and one ribosome
equivalent per engaged stock. ID2 here is the bHLH inhibitor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_adar2 import HostDelivery, tap
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_myod1 import MyodPairing, heb
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RP58Binding(PromoterBinding):
    source = "Borrow accessible-site association 1/(U T) and 2 T residence for one repressor unit."


class ID2Template(MNTTemplate):
    source = "Assume only unoccupied promoters contribute to background Pol II output as for MNT."


class HEBInhibition(MyodPairing):
    source = "Match MYOD1 1/(U T) capture and 2 T residence to isolate HEB competition."


rp58, vacant, blocked, rna, loaded, inhibitor, held = nuclear = tuple(
    cell.stock(nucleus, name, U) for name in
    ("free_zbtb18", "id2_promoter", "id2_rp58", "id2_rna", "id2_tap", "free_id2", "id2_heb_beta")
)
message, inactive, engaged = cytoplasmic = tuple(
    cell.stock(cytosol, name, U) for name in ("id2_message", "inactive_id2_message", "id2_ribosomes")
)
parts: tuple[Component, ...] = (
    RP58Binding(free=rp58, vacant=vacant, bound=blocked, opened=ac.opened, closed=ac.closed),
    ID2Template(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=vacant, message=rna),
    HostDelivery(nuclear=rna, receptor=tap.pair, loaded=loaded, message=message).named("id2_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("id2_decay"),
    # Effective completion includes rapid nuclear entry.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=inhibitor).named("id2_translation"),
    HEBInhibition(scaffold=inhibitor, partner=heb, assembled=held),
    RemodelerAccess(pool=inhibitor).named("id2_access"),
    RemodelerAccess(pool=rp58).named("rp58_access"),
    # RP58 and EGR2 (l04_id2_egr2) both draw the vacant promoter.
    RemodelerAccess(pool=vacant).named("id2_promoter_access"),
    synthesis(rp58, 0 * U / T, source="Optional nuclear RP58 input during myogenesis."),
    degradation(rp58, 0.1 / T, source="Borrow free MyoD lifetime of 10 T."),
    degradation(inhibitor, 0.1 / T, source="Match HEB free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cytoplasmic)}
