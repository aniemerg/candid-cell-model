"""O60928 RHEA:29463. Conditional retinal epithelial surface pulse.
PMID 41672996 supports lipid regulation of human Kir7.1. Rat retinal
pigment epithelium data in PMC2278447 motivate apical potassium
recycling with weak dependence of conductance on bath potassium.
Assume the shared surface pump faces this same bath.

Compare pump K recovery after a bath depletion pulse at different
PIP2 availability. Each carrier unit is an assembled Kir7.1 tetramer.
Both directions relocate a single K, conserving the two-pool sum.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KirSeven(Component):
    source = (
        "Assume equal volumes and a zero-voltage comparison. Borrow "
        "GIRK2 1 U lipid scale, rapid occupancy without depletion, "
        "and Kv1.5 permeability. Represent weak inward rectification "
        "as 80% residual outward permeability. Ignore other lipids."
    )
    channels: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    residual = parameter(0.8, within=(0, 1))
    _rate = permeability * channels * lipid / (lipid + 1 * U)
    enter = flow(source=outside, target=inside, rate=_rate * downhill.of(outside, inside),
                 publish_total=True)
    recycle = flow(source=inside, target=outside, rate=residual * _rate * downhill.of(inside, outside),
                   publish_total=True)


channels = cell.stock(cytosol, "apical_kir71", U)
route = KirSeven(channels=channels, lipid=pip2, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(channels, 0 * U / T, source="Optional mature surface pulse."),
    degradation(channels, 0.1 / T, source="Borrow Na/K pump 10 T residence."),
)
start: dict[Stock, Quantity] = {channels: 0 * U}
