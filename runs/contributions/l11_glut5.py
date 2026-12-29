"""Optional surface GLUT5 shares cytosolic fructose with ketohexokinase.

Observe outside + inside + cumulative KHK turnover for the fructose
balance. KHK consumption maintains inward driving force. With equal
volumes and no sink the net request vanishes at equal amounts.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l10_khk import fructose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FructoseExchange(Component):
    source = (
        "P22732 row 208034 IDA. Burant et al., doi:10.1016/S0021-9258(18)42067-4, "
        "human GLUT5 in Xenopus oocytes, fructose Km 6 mM. Borrow zero-trans "
        "affinity using l10_khk mapping of 1 mM per U on both sides. "
        "Assume symmetric facilitated diffusion with one competitive denominator "
        "and 1/T turnover as for KHK. At unit proteins the combined low-sugar "
        "hazard is below 1/0.8 + 1/6 per T. Allow 2/T before competition."
    )
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    km = parameter(6 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(inside, capacity=ceiling * inside, grant=proportional)
    uptake = flow(
        source=outside, target=inside, rate=turnover * surface * outside / (km + outside + inside),
        publish_total=True,
    )
    efflux = flow(
        source=inside, target=outside, rate=turnover * surface * inside / (km + outside + inside),
        publish_total=True,
    )


surface = cell.stock(cytosol, "surface_glut5", U)
outside = cell.stock(cytosol, "fructose_outside", U)
exchange = FructoseExchange(surface=surface, outside=outside, inside=fructose)
supply = synthesis(surface, 0 * U / T, source="Optional epithelial surface expression.")
loss = degradation(surface, 0.05 / T, source="Borrow the illustrative PEPT1 20 T lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {surface: 0 * U, outside: 0 * U}
