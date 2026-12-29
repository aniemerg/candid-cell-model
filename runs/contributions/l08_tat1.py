"""Human-GEM MAR05080. Isolate SLC16A10 in a basolateral cohort.

At matched internal tryptophan and external glycine compare LAT2
exchange and WARS1 charging with varied TAT1. Count one free amino
acid delivered per net passage with no accompanying ion or amino acid.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_lat2_gly import trp, trp_o
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AromaticPassage(Component):
    source = (
        "Kim et al. JBC 2001, rat TAT1 expressed in Xenopus oocytes, "
        "aromatic amino acid apparent Km about 5 mM. Use 50 U at LAT2 "
        "100 micromolar/U. doi:10.1152/physrev.00018.2006 basolateral "
        "uniport. Assume equal effective volumes, symmetric occupancy, "
        "1/T limiting turnover and no other aromatic cargo."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(50 * U, within=(0.001, 1000))
    _rate = turnover * carrier / (half + inside + outside)
    export = flow(source=inside, target=outside, rate=_rate * downhill.of(inside, outside), publish_total=True)
    uptake = flow(source=outside, target=inside, rate=_rate * downhill.of(outside, inside), publish_total=True)


active = cell.stock(cytosol, "basolateral_slc16a10", U)
parts: tuple[Component, ...] = (
    AromaticPassage(carrier=active, inside=trp, outside=trp_o),
    Access(pool=trp_o).named("external_tryptophan_access"),
    synthesis(active, 0 * U / T, source="Optional epithelial pulse."),
    degradation(active, 0.1 / T, source="Borrow MCT1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
