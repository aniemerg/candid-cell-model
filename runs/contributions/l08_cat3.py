"""Q8WY07 RHEA:32143 and PMID 11591158. Vékony, Mainz thesis,
Table 7 (openscience.ub.uni-mainz.de bitstream 8390778f-c909-45b9-84b6-0584b8b25763),
human CAT3 in oocytes. Apparent arginine and ornithine Km 0.45 and
0.91 mM become 4.5 and 9.1 U at CAT1 0.1 mM/U. Single-substrate
Vmax values 1.4 and 2.5 nmol/oocyte/h enter only as a ratio.

At equal external arginine compare RARS1 charging with and without
external ornithine. ORC1 sees both imported and ARG1-derived ornithine.
Each transport conserves its own bath plus cytosolic amino acid count.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_arg1 import arginine, ornithine
from runs.contributions.l08_cat1 import bath, downhill
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CatThree(Component):
    source = (
        "Assume competition for a common carrier, rapid symmetric "
        "binding, equal volumes and zero voltage as in CAT1. Borrow "
        "CAT1 maximal arginine turnover. Neglect lysine, countercharge "
        "and trans-stimulation. No obligatory Na movement."
    )
    carrier: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    oi: Stock = reads_amount(U)
    oo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ka = parameter(4.5 * U, within=(0.001, 1000))
    ko = parameter(9.1 * U, within=(0.001, 1000))
    _rate = turnover * carrier / (1 + (ai + ao) / ka + (oi + oo) / ko)
    _arg = _rate / ka
    _orn = _rate * (2.5 / 1.4) / ko
    arg_in = flow(source=ao, target=ai, rate=_arg * downhill.of(ao, ai), publish_total=True)
    arg_out = flow(source=ai, target=ao, rate=_arg * downhill.of(ai, ao), publish_total=True)
    orn_in = flow(source=oo, target=oi, rate=_orn * downhill.of(oo, oi), publish_total=True)
    orn_out = flow(source=oi, target=oo, rate=_orn * downhill.of(oi, oo), publish_total=True)


carrier = cell.stock(cytosol, "surface_slc7a3", U)
outside = cell.stock(cytosol, "ornithine_outside", U)
route = CatThree(carrier=carrier, ai=arginine, ao=bath, oi=ornithine, oo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional mature surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow CAT1 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, outside: 0 * U}
