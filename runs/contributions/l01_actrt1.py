"""Q8TDG2, PMID 28869610. Human ARP-T1 association with GLI1
chromatin and repression. Use a conditional keratinocyte cohort
with nuclear-accessible protein only. Compare GLI1 RNA, translation
and SUFU capture as ACTRT1 varies at matched activator inputs.
Count one promoter in each silent or productive state, one ACTRT1
per silent site. No change to ciliary architecture assumed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_gli3 import GliPromoter, site
from runs.nuclear_inventory import cell, nucleus


class Gli1Repression(GliPromoter):
    source = (
        "Assume a single repressive footprint that excludes productive "
        "binding until departure. Match GLI3 1/(U T) recruitment and "
        "2 T residence. Stable nuclear cohort over transcription pulse."
    )


free = cell.stock(nucleus, "available_actrt1", U)
bound = cell.stock(nucleus, "gli1_promoter_actrt1", U)
parts: tuple[Component, ...] = (Gli1Repression(activator=free, site=site, occupied=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
