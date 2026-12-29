"""R-HSA-216082 PMID 17339034 supports recognition of the
fibrinogen central region. Use immobilized fibrinogen with that
region exposed. Assume a single contact per accessible footprint
at this resolution, without assigning identical epitopes to alphaD
and alphaX. Borrow alphaD 1 T unit capture and 2 T residence at
permissive kindlin and divalent ions. Compare alphaD availability
for VCAM1 at fixed talin. Count one talin and one patch per bound
alphaX beta2 in this closed surface pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_itgal import BetaTwoAttachment, filament, talin
from runs.contributions.l05_itgad import site
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaXContact(MatrixContact):
    source = __doc__


receptor = cell.stock(cytosol, "surface_itgax_itgb2", U)
engaged = cell.stock(cytosol, "itgax_itgb2_talin", U)
held = cell.stock(cytosol, "fibrinogen_itgax_itgb2_talin", U)
parts: tuple[Component, ...] = (
    BetaTwoAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged).named("itgax_talin"),
    AlphaXContact(receptor=engaged, matrix=site, bound=held),
    Access(pool=engaged).named("itgax_talin_access"),
    Access(pool=site).named("matrix_fibrinogen_access"),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, engaged: 0 * U, held: 0 * U}
