"""R-HSA-199050. Select ICAM1 (PMID 7909800) and a
preassembled LFA-1 pulse. PMID 22431571 supports talin-dependent
extension. Assume a permissive kindlin-3 background and reversible
contact before force transmission. Count one opposing ICAM1 site
and one talin per ligated receptor. Borrow beta1 1 T unit-input
attachment and 2 T dwell for both steps. Compare beta1 availability
to ICAP1 as opposing ICAM1 retains talin on beta2. No cell movement
or downstream immune signaling is assigned.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_krit1 import TalinAttachment, talin, filament
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaTwoAttachment(TalinAttachment):
    source = __doc__


class IcamContact(MatrixContact):
    source = __doc__


receptor, engaged, opposing, held = (
    cell.stock(cytosol, name, U) for name in (
        "surface_itgal_itgb2", "itgal_itgb2_talin", "opposed_icam1", "icam1_itgal_itgb2_talin",
    )
)
parts: tuple[Component, ...] = (
    BetaTwoAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged),
    IcamContact(receptor=engaged, matrix=opposing, bound=held),
    Access(pool=engaged).named("lfa1_talin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, engaged, opposing, held)}
