"""Compare NADPH and NADH recovery at equal dopamine input as
COMT activity changes. Count one amine nitrogen in ammonium and
one methyl already transferred by COMT. Both orders converge at
homovanillate. MAOA regeneration remains in l10_maoa.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dopac import DopamineDeamination, hva, mao, comt
from runs.contributions.l06_dhma import MandelateFormation, active, nadp, nadph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethoxyDeamination(DopamineDeamination):
    source = (
        "PMC5067323 Fig 1 alternative dopamine processing order. "
        "Use cytosol-facing MAOA at the shared dopamine 1/(U T) "
        "dilute rate. Buffer water and assume rapid imine hydrolysis."
    )


class HomovanillateFormation(MandelateFormation):
    source = (
        "MAR06767 P30838 candidate ALDH3A1. Borrow l06_dhma "
        "1/(U² T) dilute aromatic aldehyde rate at low combined "
        "occupancy, NADP+ only. Specific activity uncertain."
    )


aldehyde = cell.stock(cytosol, "3_methoxy_4_hydroxyphenylacetaldehyde", U)
parts: tuple[Component, ...] = (
    MethoxyDeamination(resting=mao.resting, reduced=mao.reduced, dopamine=comt.product,
                       aldehyde=aldehyde, ammonium=mao.ammonium),
    HomovanillateFormation(enzyme=active, aldehyde=aldehyde, acid=hva, oxidized=nadp, reduced=nadph),
)
start: dict[Stock, Quantity] = {aldehyde: 0 * U}
