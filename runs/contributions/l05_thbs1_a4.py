"""R-HSA-265429 PMID 11980922 supports N-terminal THBS1
recognition by activated alpha4 beta1 and competition with VCAM1.
Select one exposed patch per contact as in the syndecan comparison.
Assume exclusion at that scale without assigning a shared molecular
epitope to SDC1 and integrin. Borrow JAM reinforcement's unit
encounter and 2 T residence for both ligands. At matched talin
compare JAM reinforcement and free VCAM1 as SDC1 captures THBS1.
Each complex holds one receptor and talin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l01_jam2 import engaged
from runs.contributions.l05_itga2b import site
from runs.contributions.l05_vcam1 import opposed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaFourLigand(MatrixContact):
    source = __doc__


matrix = cell.stock(cytosol, "thbs1_itga4_itgb1_talin", U)
contact = cell.stock(cytosol, "vcam1_itga4_itgb1_talin", U)
parts: tuple[Component, ...] = (
    AlphaFourLigand(receptor=engaged, matrix=site, bound=matrix).named("thbs1_a4b1"),
    AlphaFourLigand(receptor=engaged, matrix=opposed, bound=contact).named("vcam1_a4b1"),
)
start: dict[Stock, Quantity] = {matrix: 0 * U, contact: 0 * U}
