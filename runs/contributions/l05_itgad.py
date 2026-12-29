"""R-HSA-216069 description and PMID 16239428 support
fibrinogen. Use immobilized fibrinogen sites without assigning
polymerized fibrin recognition. PMID 10438935 supports VCAM1.
In a compatible myeloid cell assume stable alphaD beta2 with
permissive kindlin, talin association as in alphaL beta2 and
exclusive contacts through the same I domain. Borrow 1 T unit
encounter and 2 T residence for both ligands. Compare VCAM1
availability to alpha9 beta1 and mobile talin. Count one talin
in each engaged state, and one exposed patch per contact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_itgal import BetaTwoAttachment, filament, talin
from runs.contributions.l05_vcam1 import opposed
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaDContact(MatrixContact):
    source = __doc__


receptor, engaged, site, bound, held = (
    cell.stock(cytosol, name, U) for name in (
        "surface_itgad_itgb2", "itgad_itgb2_talin", "matrix_fibrinogen_site",
        "fibrinogen_itgad_itgb2_talin", "vcam1_itgad_itgb2_talin",
    )
)
parts: tuple[Component, ...] = (
    BetaTwoAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged).named("itgad_talin"),
    AlphaDContact(receptor=engaged, matrix=site, bound=bound).named("itgad_fibrinogen"),
    AlphaDContact(receptor=engaged, matrix=opposed, bound=held).named("itgad_vcam1"),
    Access(pool=engaged).named("itgad_talin_access"),
    Access(pool=opposed).named("opposed_vcam1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, engaged, site, bound, held)}
