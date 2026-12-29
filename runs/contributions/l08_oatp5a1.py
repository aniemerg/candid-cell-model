"""Human SLCO5A1, Q9H2Y9. PMID 42231149, HEK-OATP5A1 uptake.
Use the L-Tyr apparent Km (169.9 µM), with an assumed bath volume
giving 100 µM per U. Limit to the initial uptake interval with
negligible backflow and no competing organic solutes. The measured
estrone sulfate Km would apply to a different substrate.

Compare YARS1 loading and TTL extent with and without surface carrier.
Each Tyr entering the shared free pool leaves the finite bath.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_dtd1 import l_tyr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TyrosineUptake(Component):
    source = "Assume one substrate per active carrier per T at saturation."
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    km = parameter(1.699 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = flow(source=bath, target=free, rate=turnover * carrier * bath / (km + bath),
                  publish_total=True)


carrier = cell.stock(cytosol, "surface_oatp5a1", U)
outside = cell.stock(cytosol, "external_l_tyrosine", U)
route = TyrosineUptake(carrier=carrier, bath=outside, free=l_tyr)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0.1 * U / T, source="Assume delivery balances removal at 1 U."),
    degradation(carrier, 0.1 / T, source="Assume 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 1 * U, outside: 1 * U}
