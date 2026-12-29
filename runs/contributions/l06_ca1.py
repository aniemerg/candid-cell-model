"""Compare YRDC donor production at fixed initial gas and CA2 with
increasing CA1. Track one carbon per hydration including gas in vesicles,
bicarbonate export and fixation. No acid production is resolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarbonExchange(Component):
    source = (
        "P00915 RHEA:10748, native human stopped-flow hydration PMID 4994926. "
        "Use UniProt apparent CO2 Km 4 mM (also PMID 10550681), excluding "
        "esterase kinetics. Assumed 1 mM/U at fixed volume, no pH correction. "
        "Borrow CA3 illustrative turnover and scaled product competition "
        "to preserve the CA2 buffered 10:1 bicarbonate/gas equilibrium."
    )
    enzyme: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    km = parameter(4 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme / (km + carbon + 0.1 * base)
    hydrate = flow(source=carbon, target=base, rate=_capacity * carbon, publish_total=True)
    dehydrate = flow(source=base, target=carbon, rate=_capacity * base * 0.1, publish_total=True)


active = cell.stock(cytosol, "active_ca1", U)
parts: tuple[Component, ...] = (
    CarbonExchange(enzyme=active, carbon=gas, base=bicarbonate),
    synthesis(active, 0 * U / T, source="Optional active CA1. Total hepatocyte copies do not specify holoenzyme."),
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime of CA2."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
