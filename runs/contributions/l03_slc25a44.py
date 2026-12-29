"""Q96H78 RHEA:29703. PMID 31435015 supports mitochondrial
branched chain amino acid transport in brown fat. Select a conditional
inward pulse of leucine and valine with rapid outer membrane transit.
No obligate counterion assigned. Use the existing LARS2 leucine
allocation for BCAT2 and the same cytosolic valine as VARS1.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_bcat2 as matrix_pool
from runs.contributions.l05_dus2 import valine
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BranchedImport(Component):
    source = (
        "Assume mutually exclusive occupancy with equal 1 U midpoints "
        "for this comparison. Use 1/T saturation like SFXN1. Ignore "
        "reverse transport over the substrate loading interval."
    )
    enzyme: Stock = reads_amount(U)
    leu: Stock = reads_amount(U)
    val: Stock = reads_amount(U)
    leu_m: Stock = reads_amount(U)
    val_m: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme / (1 * U + leu + val)
    import_leu = flow(source=leu, target=leu_m, rate=_capacity * leu, publish_total=True)
    import_val = flow(source=val, target=val_m, rate=_capacity * val, publish_total=True)


active = cell.stock(matrix, "active_slc25a44", U)
route = BranchedImport(enzyme=active, leu=leucine, val=valine,
                       leu_m=matrix_pool.leucine, val_m=matrix_pool.valine)
parts: tuple[Component, ...] = (
    route, Access(pool=valine).named("cytosolic_valine_access"),
    synthesis(active, 0 * U / T, source="Optional brown adipocyte carrier cohort."),
    degradation(active, 0.05 / T, source="Borrow BCAT2 mean lifetime of 20 T."),
)
# At fixed valine vary LAT2 leucine input. Compare KIV production.
# Imported valine equals matrix remainder plus BCAT2 valine turnover.
start: dict[Stock, Quantity] = {active: 0 * U}
