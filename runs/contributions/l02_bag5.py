"""Q9UL15. Kalia et al. Neuron 2004 S0896627304007627.
Use direct BAG5 interaction with Parkin and reported inhibition of
ligase activity. Model an upper bound where occupied soluble Parkin
cannot dock with charged UBC13. Omit effects on HSP70 and do not
assign an affinity for mitochondrial or client-bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_ub import parkin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BagFiveBinding(Component):
    source = (
        "Assume one BAG5 per free ligase and match l09_prkn_aggregate "
        "1/(U T) docking and 0.5/T escape. Free ligase remains subject "
        "to existing shared allocation after release."
    )
    factor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * factor * ligase,
                    per_cycle=[move(1, factor, held), spend(1, ligase)], publish_extent=True)
    detach = cycle(rate=release * held, per_cycle=[move(1, held, factor), form(1, ligase)])


free = cell.stock(cytosol, "available_bag5", U)
held = cell.stock(cytosol, "bag5_parkin", U)
parts: tuple[Component, ...] = (
    BagFiveBinding(factor=free, ligase=parkin, held=held),
    Access(pool=free).named("free_bag5_access"),
    synthesis(free, 0 * U / T, source="Optional pulse. Liver total does not specify free protein."),
    degradation(free, 0.05 / T, source="Borrow BAG2 lifetime without hepatic hours conversion."),
)
# Compare HDAC6 cargo arrival at matched charged E2. Include held
# once in both BAG5 and Parkin balances, with no ubiquitin committed.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
