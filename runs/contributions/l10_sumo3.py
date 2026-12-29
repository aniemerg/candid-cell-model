"""Test whether a mature SUMO3 pulse redirects E1 and UBC9 from SUMO2.

Hold mature SUMO2, RAR/RXR and E1 fixed at input. Follow SUMO2 charging
and total tagged RARB2 occupancy. Add the third thioesters to the two
enzyme balances. Mature, E1-loaded, E2-loaded and singly attached SUMO3
sum to its input. Follow the first transfer before chain elongation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_rxra import bound
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_arf import free
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_rxra import RxraPause, senp6
from runs.contributions.l10_uba2 import SumoCharging, e1
from runs.nuclear_inventory import cell, nucleus


class SumoThreeCharging(SumoCharging):
    source = (
        "Reactome R-HSA-2993781 and R-HSA-2993769. PMID 11451954 "
        "supports shared SAE1/SAE2 and UBC9 use in vitro for SUMO3. "
        "Borrow 1 U/T at unit inputs from l10_uba2 for both steps. "
        "Paralog-specific kinetic differences unresolved."
    )


class SumoThreePause(RxraPause):
    source = (
        "PMID 26116533. Model RXRalpha Lys108 modification by SUMO3 "
        "with the same illustrative 0.5/T unit donor hazard and "
        "0.5/T unit SENP6 removal as SUMO2. Exclude Lys245, reported "
        "as specific to SUMO2 with PIAS4."
    )


mature = cell.stock(nucleus, "mature_sumo3", U)
loaded = cell.stock(nucleus, "sae1_uba2_sumo3_thioester", U)
charged = cell.stock(nucleus, "ubc9_sumo3_thioester", U)
paused = cell.stock(nucleus, "rarb2_rar_sumo3_rxra", U)
charging = SumoThreeCharging(e1=e1, thioester=loaded, sumo=mature, ubc9=free,
                             loaded=charged, atp=atp_c, amp=amp, ppi=ppi)
pause = SumoThreePause(receptor=bound, marked=paused, donor=charged, discharged=free,
                       sumo=mature, protease=senp6)
parts: tuple[Component, ...] = (charging, pause)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mature, loaded, charged, paused)}
