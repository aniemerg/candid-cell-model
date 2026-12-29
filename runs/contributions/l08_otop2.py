"""OTOP2 Q7RTS6 RHEA:34979. Mouse channel recordings
(doi:10.7554/eLife.77946) support conduction near neutral pH,
alkaline outward current and micromolar zinc inhibition. Transfer
direction to a human epithelial cohort. Use buffered proton amounts
as proxies near neutral conditions. Do not extrapolate to strong acid.

At fixed intracellular acid load compare NHE1 sodium demand as ZIP4
removes external zinc. Proton equivalents move between the same two
pools as MCT1. Assume negligible zinc sequestration.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_zip4 import outside as zinc
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OtopTwo(Component):
    source = (
        "Assume independent inhibition by external acid at 1 U and "
        "Zn at 1 U (10 µM on the ZIP1 scale). Borrow OTOP3 open "
        "permeability and equal volumes at zero voltage."
    )
    pores: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    acid_half = parameter(1 * U, within=(0.001, 1000))
    zinc_half = parameter(1 * U, within=(0.001, 1000))
    _rate = permeability * pores / (1 + external / acid_half) / (1 + zinc / zinc_half)
    entry = flow(source=external, target=internal, rate=_rate * downhill.of(external, internal),
                 publish_total=True)
    exit_h = flow(source=internal, target=external, rate=_rate * downhill.of(internal, external),
                  publish_total=True)


pores = cell.stock(cytosol, "surface_otop2", U)
route = OtopTwo(pores=pores, external=h_out, internal=h_in, zinc=zinc)
parts: tuple[Component, ...] = (
    route,
    synthesis(pores, 0 * U / T, source="Optional epithelial pore delivery."),
    degradation(pores, 0.1 / T, source="Borrow NHE1 surface lifetime 10 T."),
)
start: dict[Stock, Quantity] = {pores: 0 * U}
