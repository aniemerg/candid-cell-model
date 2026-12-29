"""R-HSA-265425 PMID 7505120 supports human endothelial
alphaVbeta3 association with immobilized VWF. Restrict the
shared C4 inventory to accessible solid-phase sites. Assume
mutual exclusion at a single site with alphaIIb beta3 when
coexpressed, and use the same 1 T unit encounter and 2 T dwell.
Compare fibronectin availability at fixed talin. Count one VWF
site and one talin in each occupied receptor."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_tenascin import engaged
from runs.contributions.l05_vwf import c4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndothelialVwf(MatrixContact):
    source = __doc__


held = cell.stock(cytosol, "vwf_itgav_itgb3_talin", U)
parts: tuple[Component, ...] = (
    EndothelialVwf(receptor=engaged, matrix=c4, bound=held),
    Access(pool=c4).named("vwf_c4_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
