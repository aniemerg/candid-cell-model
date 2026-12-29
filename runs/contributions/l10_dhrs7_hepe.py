"""MAR02546. At fixed total C20 lipid and matched TXNRD1 input,
compare NADPH availability starting with alcohol or ketone. One
NADP(H) changes state per interconversion. No export assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HydroxyEicosanoidExchange(Component):
    source = (
        "PMID 8847485 human 5-HEDH accepts 5-HEPE and 5-HETE similarly. "
        "doi:10.1038/s41586-026-11121-2 assigns reversible human 5-HETE "
        "redox to DHRS7. Extrapolate enzyme identity and reversibility "
        "to 5-HEPE conditionally. Assume cytosolic NADP(H) access and "
        "symmetric dilute 1/T unit-input rates at buffered pH."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * enzyme * alcohol * ox,
                    per_cycle=[move(1, alcohol, ketone), move(1, ox, red)], publish_extent=True)
    reduce = cycle(rate=reduction * enzyme * ketone * red,
                   per_cycle=[move(1, ketone, alcohol), move(1, red, ox)], publish_extent=True)


active = cell.stock(cytosol, "er_active_dhrs7", U)
hepe = cell.stock(cytosol, "5s_hepe", U)
oxo = cell.stock(cytosol, "5_oxo_epe", U)
route = HydroxyEicosanoidExchange(enzyme=active, alcohol=hepe, ketone=oxo, ox=nadp, red=nadph)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional microsomal DHRS7 supply."),
    degradation(active, 0.05 / T, source="Borrow DHRS7B mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, hepe: 0 * U, oxo: 0 * U}
