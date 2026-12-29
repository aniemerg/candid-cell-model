"""A conditional substrate pulse, independent of routine human tRNA maturation.

Supply 0.2 U ligated tRNA carrying an internal 2-prime phosphate. Compare
TRPT1 activity on and off and follow NNMT use of released nicotinamide.
Each transferred phosphate remains in one cyclic product, with one
repaired RNA equivalent. No tRNA identity or charging competence inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TRPT1Transfer(Component):
    source = (
        "Q86TN4 row 514205 (IMP), EC 2.7.1.160. PMC11138648 human "
        "TRPT1 complementation supports catalytic capability. Mouse "
        "PMID 18094117 argues against a requirement in normal mammalian "
        "splicing. Assume cytosolic access to a special substrate only, "
        "net forward turnover and 1/T fractional repair at 1 U NAD+ "
        "and 0.25 U enzyme, comparable to modeled RNA decapping."
    )
    enzyme: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    activity = parameter(4 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * ligated * nad,
        per_cycle=[move(1, ligated, repaired), spend(1, nad), form(1, nam), form(1, cyclic)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_trpt1", U)
ligated = cell.stock(cytosol, "ligated_trna_internal_2p", U)
repaired = cell.stock(cytosol, "trpt1_repaired_trna", U)
cyclic = cell.stock(cytosol, "adp_ribose_1_2_cyclic_phosphate", U)
route = TRPT1Transfer(
    enzyme=active, ligated=ligated, repaired=repaired, nad=nad, nam=nicotinamide, cyclic=cyclic,
)
supply = synthesis(active, 0.025 * U / T, source="Assume balanced supply at 0.25 U.")
loss = degradation(active, 0.1 / T, source="Assume a 10 T lifetime, longer than this pulse.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0.25 * U, ligated: 0 * U, repaired: 0 * U, cyclic: 0 * U}
