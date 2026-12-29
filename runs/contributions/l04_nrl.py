"""P54845, PMID 15347652. Conserved rhodopsin promoter synergy
in vertebrate reporter systems motivates a conditional human rod
cohort. Resolve only the joint increment. Assume one NRL dimer
equivalent before one CRX per promoter. Use a supplied weight
of up to 0.001 U of background Pol II output as for PCSK9.
Compare TAP use and ER opsin available for COPII at fixed CRX
while varying competent NRL. Count primed and active toward NRL
and one CRX per active site. Every completed chain enters the
existing ER pool, without a retinal charge until later delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_adar2 import HostDelivery, tap
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spata7 import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RodTranscript(MNTTemplate):
    source = "Borrow Pol II background allocation. Pool processing before explicit TAP export."


nrl, crx, site, primed, active, processed, loaded = nuclear = tuple(
    cell.stock(nucleus, key, U) for key in (
        "rod_nrl_dimer", "rod_crx", "rho_promoter", "rho_nrl", "rho_nrl_crx", "rho_processed", "rho_tap",
    )
)
message, inactive, busy = (cell.stock(cytosol, "rod_opsin_" + key, U)
                           for key in ("mrna", "inactive_mrna", "ribosomes"))
parts: tuple[Component, ...] = (
    # Match the hepatic SREBF2 1 T unit capture and 2 T residence.
    CapPartner(cap=site, partner=nrl, occupied=primed, association=1 / (U * T)).named("rho_nrl"),
    Access(pool=primed).named("rho_nrl_access"),
    CapPartner(cap=primed, partner=crx, occupied=active, association=1 / (U * T)).named("rho_crx"),
    RodTranscript(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=active, message=processed),
    HostDelivery(nuclear=processed, receptor=tap.pair, loaded=loaded, message=message).named("rho_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("rho_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=er).named("rho_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, message, inactive, busy)}
