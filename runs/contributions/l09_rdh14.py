"""Q9HBH5 RHEA:25033, PMID 12435598 human microsomal PAN2/RDH14.
Apparent Km 0.65 µM NADP+ and 0.32 µM NADPH. Use an illustrative
10 µM per U accessible cofactor, hence 0.065 U and 0.032 U. Assume
access to free cytosolic retinoids at the membrane, with buffered H+.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinoidExchange(Component):
    source = (
        "Approximate competing cofactor occupancy and dilute retinoids. "
        "Borrow ~4-fold higher reductive efficiency at saturating "
        "cognate cofactor. Set oxidation to the HSD17B13 unit-input "
        "scale. No equilibrium constant inferred."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidation = parameter(0.25 / (U * T), nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    _ox = oxidized / (0.065 * U)
    _red = reduced / (0.032 * U)
    _available = enzyme / (1 + _ox + _red)
    oxidize = cycle(rate=oxidation * _available * _ox * alcohol,
                    per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)])
    reduce = cycle(rate=reduction * _available * _red * aldehyde,
                   per_cycle=[move(1, aldehyde, alcohol), move(1, reduced, oxidized)])


active = cell.stock(cytosol, "microsomal_active_rdh14", U)
parts: tuple[Component, ...] = (
    RetinoidExchange(enzyme=active, alcohol=retinol, aldehyde=retinal, oxidized=nadp, reduced=nadph),
    synthesis(active, 0.1 * U / T, source="Assume insertion matching HSD17B13."),
    degradation(active, 0.1 / T, source="Borrow 10 T HSD17B13 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
