"""P0DKB6 RHEA:64720 PMIDs 27317664 and 35278701. Select the
germ-cell MPC1L:MPC2 heterodimer with finite inserted subunits.
Only free MPC2 outside existing somatic carrier units can assemble.
No default overlap of the two expression contexts is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import gradient, substrate
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AlternateMPC(Component):
    source = (
        "Assume unit-input 1 T assembly and stable free subunits "
        "over the pulse. Borrow somatic MPC 1 U pyruvate midpoint, "
        "8 U drive midpoint and 2/T maximal turnover. Buffer matrix "
        "protons, spending one gradient equivalent per pyruvate."
    )
    variant: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    assemble = cycle(rate=binding * variant * partner,
                     per_cycle=[spend(1, variant), spend(1, partner), form(1, carrier)])
    enter = cycle(
        rate=turnover * carrier * outside / (1 * U + outside) * drive / (8 * U + drive),
        per_cycle=[move(1, outside, inside), spend(1, drive)], publish_extent=True,
    )


variant = cell.stock(matrix, "free_mpc1l", U)
partner = cell.stock(matrix, "free_mpc2", U)
active = cell.stock(matrix, "active_mpc1l_mpc2", U)
route = AlternateMPC(variant=variant, partner=partner, carrier=active,
                     outside=pyruvate, inside=substrate, drive=gradient)
parts: tuple[Component, ...] = (
    route, degradation(active, 0.05 / T, source="Borrow somatic complex 20 T lifetime."),
)
# At equal total MPC2 decrease somatic carrier input by the free
# partner pulse. Compare PDC access and ATP synthase drive use.
start: dict[Stock, Quantity] = {variant: 0 * U, partner: 0 * U, active: 0 * U}
