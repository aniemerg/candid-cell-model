"""At fixed TRMT112, vary BUD23 and follow nuclear G1639 methylation
and competing matrix import. Count one cofactor in the pair, active,
pre-40S-bound and marked states. Existing basal supply is unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l06_trmt112 import free
from runs.contributions.l04_wbscr22 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Bud23Assembly(Component):
    source = (
        "CPX-2871, R-HSA-6790980, PMID 26214185. Model one WBSCR22 "
        "and one TRMT112. Assume cytosolic capture before import for "
        "this extra cohort, with free WBSCR22 less stable than assembled "
        "enzyme. Borrow 1 T unit-input capture and 1 T nuclear transit. "
        "SAM enters at transfer in l04_wbscr22. No obligatory dependence "
        "of maturation on methylation inferred."
    )
    protein: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=capture * protein * cofactor,
                 per_cycle=[move(1, protein, assembled), spend(1, cofactor)])
    enter = flow(source=assembled, target=nuclear, rate=transit * assembled, publish_total=True)


protein = cell.stock(cytosol, "free_wbscr22", U)
assembled = cell.stock(cytosol, "wbscr22_trmt112", U)
parts: tuple[Component, ...] = (
    Bud23Assembly(protein=protein, cofactor=free, assembled=assembled, nuclear=active),
    Access(pool=protein).named("bud23_access"),
    synthesis(protein, 0 * U / T, source="Optional additional WBSCR22 input."),
    degradation(protein, 0.2 / T, source="Assume free loss twice the nuclear complex rate."),
)
start: dict[Stock, Quantity] = {protein: 0 * U, assembled: 0 * U}
