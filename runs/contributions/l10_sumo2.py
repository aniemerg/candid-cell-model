"""Distinguish SUMO2 and SUMO1 through shared charging and receptor use.

Add mature SUMO2 at fixed RAR/RXR. Compare SUMO1-UBC9 formation and
p300 recruitment. Count both E1 thioesters with free E1, both UBC9
thioesters with discharged UBC9 and both paused forms with RARB2 sites.
Editing restores each paralog separately. Do not exchange their tags.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_rxra import bound
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_arf import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_rxra import RxraPause, senp6
from runs.contributions.l10_uba2 import SumoCharging, e1
from runs.nuclear_inventory import cell, nucleus


class SumoTwoCharging(SumoCharging):
    source = (
        "Reactome R-HSA-2993784 and R-HSA-2993790. Assume mature SUMO2 "
        "uses the same effective 1 U/T unit-input rates as SUMO1 and "
        "the same 2/T free E2 access ceiling as E1. Omit chain formation."
    )


class SumoTwoPause(RxraPause):
    source = (
        "PMID 26116533 reports human RXRalpha Lys108 modification with "
        "all SUMO isoforms. Borrow the l10_rxra single-tag pause and "
        "SENP6 recovery rates as a matched comparison. Equal residence "
        "and transcriptional effects across paralogs remain assumptions."
    )


mature = cell.stock(nucleus, "mature_sumo2", U)
loaded = cell.stock(nucleus, "sae1_uba2_sumo2_thioester", U)
charged = cell.stock(nucleus, "ubc9_sumo2_thioester", U)
paused = cell.stock(nucleus, "rarb2_rar_sumo2_rxra", U)
charging = SumoTwoCharging(e1=e1, thioester=loaded, sumo=mature, ubc9=free,
                           loaded=charged, atp=atp_c, amp=amp, ppi=ppi)
pause = SumoTwoPause(receptor=bound, marked=paused, donor=charged, discharged=free,
                     sumo=mature, protease=senp6)
# Owner policy for mature SUMO2, which chain initiation (l06_kiaa1586) also draws on.
parts: tuple[Component, ...] = (
    charging, pause, Access(pool=free).named("free_ubc9_access"),
    Access(pool=mature).named("mature_sumo2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mature, loaded, charged, paused)}
