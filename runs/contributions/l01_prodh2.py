"""Add trans-4-hydroxy-L-proline to follow shared complex III substrate.

One hydroxyproline yields one hydroxy-P5C and converts one oxidized Q to
QH2. Enzyme-bound FAD cycles internally. This product stays separate
from P5C and from the later HOGA1 substrate until intervening reactions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_respiration import ubiquinone, ubiquinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HydroxyprolineOxidation(Component):
    source = (
        "Q9UF12 rows 739826-7 inner membrane, 739821 quinone IEA. "
        "PMC4377293 recombinant human PRODH2 with CoQ1 supports selecting "
        "hydroxyproline over the generic proline annotation. Assume access "
        "to endogenous respiratory quinone on the matrix face, low donor "
        "and acceptor occupancy and 1/T at unit enzyme and Q as in "
        "l05_cad DHODH. No conversion from soluble analog kinetics."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * substrate * q,
        per_cycle=[spend(1, substrate), spend(1, q), form(1, product), form(1, qh2)],
        publish_extent=True,
    )


active = cell.stock(matrix, "inner_membrane_holo_prodh2", U)
hyp = cell.stock(matrix, "trans_4_hydroxyproline", U)
product = cell.stock(matrix, "3_hydroxy_p5c", U)
reaction = HydroxyprolineOxidation(enzyme=active, substrate=hyp, product=product,
                                   q=ubiquinone, qh2=ubiquinol)
supply = synthesis(active, 0.05 * U / T, source="Assume import and flavin loading balance 1 U active.")
loss = degradation(active, 0.05 / T, source="Assume 20 T functional lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, hyp: 0 * U, product: 0 * U}
