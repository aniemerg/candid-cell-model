"""R-HSA-199032. Cell doi:10.1016/0092-8674(93)90305-A
supports MAdCAM1 preference and higher activation requirement for
VCAM1. Assume twofold lower effective capture of VCAM1 at partial
activation, with 1/(U T) MAdCAM1 capture and 2 T residence for both.
Select MAdCAM1 isoform 1 and preformed alpha4 beta7. Count one
talin per attached receptor and one opposed site per occupied
receptor. Compare mobile talin and free VCAM1 as MAdCAM1 varies
in a short surface adhesion pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_vcam1 import opposed
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaSevenAttachment(TalinAttachment):
    source = "Assume beta1-like 1 T capture and 2 T dwell under permissive kindlin."


class AddressinBinding(MatrixContact):
    source = __doc__


receptor, engaged, site, bound, alternate = (
    cell.stock(cytosol, name, U) for name in (
        "surface_itga4_itgb7", "itga4_itgb7_talin", "opposed_madcam1_1",
        "madcam1_itga4_itgb7_talin", "vcam1_itga4_itgb7_talin",
    )
)
parts: tuple[Component, ...] = (
    BetaSevenAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged),
    AddressinBinding(receptor=engaged, matrix=site, bound=bound).named("madcam1_a4b7"),
    AddressinBinding(receptor=engaged, matrix=opposed, bound=alternate,
                     association=0.5 / (U * T)).named("vcam1_a4b7"),
    Access(pool=engaged).named("itga4_itgb7_talin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, engaged, site, bound, alternate)}
