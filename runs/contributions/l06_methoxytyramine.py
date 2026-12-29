"""Compare NADPH and NADH recovery at equal dopamine input as
COMT activity changes. Count one amine nitrogen in ammonium and
one methyl already transferred by COMT. Both orders converge at
homovanillate. MAOA regeneration remains in l10_maoa.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dopac import hva
from runs.contributions.l06_dhma import MandelateFormation, active, nadp, nadph
from runs.contributions.l05_methoxytyramine import aldehyde
from runs.contributions.l09_turnover import Access


class HomovanillateFormation(MandelateFormation):
    source = (
        "MAR06767 P30838 candidate ALDH3A1. Borrow l06_dhma "
        "1/(U² T) dilute aromatic aldehyde rate at low combined "
        "occupancy, NADP+ only. Specific activity uncertain."
    )


parts: tuple[Component, ...] = (
    Access(pool=aldehyde).named("homovanillin_access"),
    HomovanillateFormation(enzyme=active, aldehyde=aldehyde, acid=hva, oxidized=nadp, reduced=nadph),
)
start: dict[Stock, Quantity] = {}
