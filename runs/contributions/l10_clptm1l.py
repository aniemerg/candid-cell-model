"""Connect l06_pigy to the luminal GlcN-PI substrate of l05_pigw.

Q96KA5 GO:0017128 and GO:0005789. PMCID PMC9169118, human cells and
reconstituted lipid transport, supports CLPTM1L-mediated GlcN-PI scrambling
during GPI synthesis. PIGL first removes the N-acetyl group from GlcNAc-PI
on the cytosolic side. Use the existing cytosol index for distinct ER
leaflet stocks and buffer water. No ATP charged for scrambling.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_pigw import precursor
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l06_pigy import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GpiPresentation(Component):
    source = (
        "Assume equal leaflet capacities and symmetric transfer on a 1 T "
        "scale at unit active protein. Luminal consumption can sustain net "
        "entry. No claim of exclusive transport by CLPTM1L."
    )
    deacetylase: Stock = reads_amount(U)
    scramblase: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    deacetylate = cycle(
        rate=activity * deacetylase * acetylated,
        per_cycle=[spend(1, acetylated), form(1, cyt), form(1, released)],
        publish_extent=True,
    )
    enter = flow(source=cyt, target=lumen, rate=exchange * scramblase * cyt, publish_total=True)
    return_lipid = flow(source=lumen, target=cyt, rate=exchange * scramblase * lumen, publish_total=True)


pigl = cell.stock(cytosol, "er_active_pigl", U)
active = cell.stock(cytosol, "er_active_clptm1l", U)
cyt = cell.stock(cytosol, "er_cytosolic_glcn_pi", U)
path = GpiPresentation(deacetylase=pigl, scramblase=active, acetylated=product,
                       released=acetate, cyt=cyt, lumen=precursor)
parts: tuple[Component, ...] = (
    path,
    *(part for enzyme in (pigl, active) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced ER delivery."),
        degradation(enzyme, 0.1 / T, source="Borrow PIGW mean lifetime 10 T."),
    )),
)
# No deacetylated precursor before the PI pulse. Compare PIGW acylation at fixed PI.
start: dict[Stock, Quantity] = {pigl: 1 * U, active: 1 * U, cyt: 0 * U}
