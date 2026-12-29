"""Resolve MAR11802 S1P export in an endothelial SPNS2 cohort.

Q8IVW8, PMID 37224812 supports facilitated diffusion. Choose this
mechanism for an outward gradient. No ABC ATP charge in this case.
ATP is already spent by SPHK1 during synthesis or after PLPP3 salvage.
At fixed SPHK1 compare S1PR1 activation and SGPL1 cleavage with
different surface exporter amounts. Count the sphingoid backbone
in both free and phosphorylated pools and bound ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_plpp3 import outside_s1p
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_sphingosine import s1p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SphingolipidRelease(Component):
    source = (
        "Assume rapidly accessible inner and outer leaflet fractions "
        "with equal amount scales, 1 U occupancy midpoint and 1/T "
        "turnover as for the S1PR1 capture comparison. Limit to net "
        "export and stop when the gradient disappears."
    )
    surface: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    release = flow(source=inner, target=outer,
                   rate=turnover * surface * downhill.of(inner, outer) / (half + inner + outer),
                   publish_total=True)


active = cell.stock(cytosol, "surface_spns2", U)
parts: tuple[Component, ...] = (
    SphingolipidRelease(surface=active, inner=s1p, outer=outside_s1p),
    synthesis(active, 0 * U / T, source="Optional endothelial pulse only."),
    degradation(active, 0.1 / T, source="Assume 10 T surface residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
