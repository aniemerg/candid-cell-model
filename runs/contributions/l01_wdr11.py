"""PMID 29263200, Fig EV2 WDR11 association with PTCH1 GLI sites.
Model the receiving cell with apposed DHH supplied at its boundary.
Treat GLI3 as a partner, not a transcript induced by WDR11. Compare
DHH partition and SMO entry as nuclear WDR11 varies. Count pair and
occupied in both scaffold and GLI3 totals. One receptor per completed
translation through secretion, free surface and bound ligand states.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_gli3 import GliMessage, GliPromoter
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_hhip import receptor
from runs.contributions.l12_stk36 import nuclear
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class WdrGli(SkaPairing):
    source = (
        "Assume permissive EMX1 and a nuclear WDR11 pulse, binding "
        "full-length activated GLI3 on the CBP 1/(U T), 0.5/T scale. "
        "Represent both promoter elements by one functional site. "
        "Borrow GLI1 transcription weight and rapid mRNA processing. "
        "Lump membrane insertion and folding into completed translation."
    )


wdr, pair, site, occupied = (
    cell.stock(nucleus, name, U) for name in
    ("available_wdr11", "wdr11_gli3", "ptch1_promoter", "ptch1_promoter_wdr11_gli3")
)
message, inactive, engaged, er, loaded, outbound, golgi = (
    cell.stock(cytosol, "ptch1_" + name, U) for name in
    ("mrna", "inactive_mrna", "ribosomes", "er", "copii", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    WdrGli(first=wdr, second=nuclear, pair=pair),
    Access(pool=nuclear).named("nuclear_phospho_gli3_access"),
    Access(pool=pair).named("wdr11_gli3_access"),
    # The WDR11:GLI3 activator here and the GLI3 repressor of
    # l07_ptch1_gli3r both draw the promoter site, so its one sharing
    # policy sits here with the owner of the stock.
    Access(pool=site).named("ptch1_promoter_access"),
    GliPromoter(activator=pair, site=site, occupied=occupied).named("ptch1_binding"),
    GliMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("ptch1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("ptch1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=er).named("translate_ptch1"),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("ptch1_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("ptch1_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    wdr, pair, site, occupied, message, inactive, engaged, er, loaded, outbound, golgi,
)}
