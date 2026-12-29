"""SLC8A2 Q9UPR5 RHEA:69955. doi:10.1515/hsz-2022-0253
summarizes the absence of Na-dependent inactivation in NCX2.
Retain the reverse substrate effect of Na but omit the pause
used by NCX3. Assume permissive regulatory calcium for this pulse.

Compare calcium available to PMCA and sodium pump demand after
a GAT1 load for equal surface NCX2 versus NCX3. Each net calcium
export transfers three Na inward, carrying one net positive charge
under the imposed clamp. Include both ion inventories and other fluxes.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_ncx1 import SodiumCalciumExchange, calcium, bath, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalExchange(SodiumCalciumExchange):
    source = (
        "Borrow NCX1 low occupancy rates, 0.1/T forward per "
        "exchanger at 3 U bath Na and 1 U cytosolic Ca. Hold "
        "the same tenfold forward electrical bias for comparison."
    )


active = cell.stock(cytosol, "surface_ncx2", U)
exchange = NeuronalExchange(active=active, na_in=sodium_in, na_out=sodium_out,
                            ca_in=calcium, ca_out=bath).named("ncx2_neuronalexchange")
parts: tuple[Component, ...] = (
    exchange,
    synthesis(active, 0 * U / T, source="Optional neuronal surface delivery."),
    degradation(active, 0.1 / T, source="Borrow NCX1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
