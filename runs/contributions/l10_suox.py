"""Single-turnover nitrite reduction by a pre-reduced SUOX cohort.

R03 P51687 GO:0098809 IDA 297603 cites PMID 41337830, electrochemical
activity with a mediator, which does not identify a cellular donor. PMID
25314640 observed only one nitrite turnover with sulfite. Accordingly
start after reduction of the molybdenum center and retain the enzyme in
a one-electron-spent state. Do not assume sustained electron delivery
by sulfite, cytochrome c or NADH. No endogenous rate is inferred.

Index the intermembrane space under the mitochondrial ledger (GO:0005758
ISS 297607). Assume rapid NO redistribution to the existing CYGB pool.
Follow nitrite + NO + nitrate across this pulse and CYGB oxidation. Hold
protein totals fixed, with no replenishment or reactivation in this interval.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_cygb import nitric_oxide
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class NitritePulse(Component):
    source = (
        "PMID 25314640, human holoenzyme, Mo(IV) to Mo(V) coupled to "
        "one nitrite to NO. Assume loaded heme and molybdenum cofactor, "
        "water and protons buffered. Illustrative 1 T wait at 1 U nitrite."
    )
    reduced: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    nitrite: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * reduced * nitrite,
        per_cycle=[move(1, reduced, spent), move(1, nitrite, product)], publish_extent=True,
    )


reduced = cell.stock(matrix, "ims_suox_mo_iv", U)
spent = cell.stock(matrix, "ims_suox_mo_v", U)
nitrite = cell.stock(matrix, "ims_nitrite", U)
pulse = NitritePulse(reduced=reduced, spent=spent, nitrite=nitrite, product=nitric_oxide)
parts: tuple[Component, ...] = (pulse,)
# Optional tracer comparison, add nitrite to pre-reduced sites matching CYGB capacity.
start: dict[Stock, Quantity] = {reduced: 0.25 * U, spent: 0 * U, nitrite: 0 * U}
