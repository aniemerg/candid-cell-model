"""O75928. PMC6672631, PIASx-dependent SUMO1 modification of
MEF2A in cell assays and transcriptional repression in neurons.
Extrapolate to the optional SLC2A4 promoter cohort only when
permissive phosphorylation and nuclear PIASx are present. Use
PIAS2-1 as a candidate without claiming isoform selectivity.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_park7 import PiasAlphaContact, pias2a, charged, free, released
from runs.contributions.l07_slc2a4rg import mef2a
from runs.contributions.l07_suz12 import Suz12Transfer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Mef2aTransfer(Suz12Transfer):
    source = (
        "One SUMO per competent MEF2A unit. Approximate repression "
        "as exclusion from productive GEF cooperation until editing. "
        "Borrow PARK7 unit binding, transfer at 1/(U T) and effective "
        "0.5/T editing. Return discharged UBC9 immediately and free "
        "SUMO1 on editing. No new ligase or MEF2A supply."
    )


held = cell.stock(nucleus, "pias2a_mef2a", U)
marked = cell.stock(nucleus, "sumo1_mef2a", U)
parts: tuple[Component, ...] = (
    PiasAlphaContact(scaffold=pias2a, partner=mef2a, assembled=held).named("pias2a_mef2a_contact"),
    Mef2aTransfer(client=mef2a, held=held, tagged=marked, ligase=pias2a,
                  donor=charged, spent=free, sumo=released),
    Access(pool=mef2a).named("mef2a_access"),
    Access(pool=held).named("pias2a_mef2a_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, marked: 0 * U}
