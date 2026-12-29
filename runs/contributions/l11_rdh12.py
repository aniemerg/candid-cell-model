"""ER RDH12 draws on free all-trans-retinal and cytosolic NADPH.

At fixed RDH13 and shared aldehyde input compare RBP1 loading and
remaining NADPH. Keep other tissue-specific retinoid pulses separate.
A reduction returns one free alcohol and one oxidized cofactor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HighAffinityReduction(Component):
    source = (
        "Q96NR8 reverse RHEA:25033. PMID 15865448 purified human RDH12 "
        "apparent Km 0.04 micromolar all-trans-retinal and 1.2 micromolar "
        "NADPH. Use l03_rdh13 scale of 10 micromolar/U for both, yielding "
        "0.004 U and 0.12 U. Assume independent occupancy at cytosolic "
        "ER face, reductive window, no competing C9 aldehydes, buffered "
        "H+ and matched RDH13 1/T maximal turnover. Reuse its allocation."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    retinal_half = parameter(0.004 * U, within=(0.0001, 1000))
    nadph_half = parameter(0.12 * U, within=(0.0001, 1000))
    reduce = cycle(rate=turnover * enzyme * substrate / (substrate + retinal_half)
                   * donor / (donor + nadph_half),
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "er_active_rdh12", U)
route = HighAffinityReduction(enzyme=active, substrate=retinal, product=retinol, donor=nadph, spent=nadp)
supply = synthesis(active, 0 * U / T, source="Optional mature ER RDH12 cohort.")
loss = degradation(active, 0.05 / T, source="Borrow RDH11 effective 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
