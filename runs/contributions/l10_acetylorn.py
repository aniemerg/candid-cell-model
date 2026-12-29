"""Human-GEM 2.2 MAR08425, RHEA:15944. Assume a small N2-acetyl-
L-ornithine cohort accessible to free cytosolic ACY1. Leave N5 species
outside this reaction. Use the shared dimer after leucine engagement.
Liberated ornithine can exchange through ORC1 or supply GATM. Reverse
transfer competes for acetate with ACSS2. One C5 and one C2 unit per
acetylated molecule, water buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_acy1 import active, acetate
from runs.contributions.l06_arg1 import ornithine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OrnithineSalvage(Component):
    source = (
        "Q03154 substrate assignment and reversibility from MAR08425. "
        "Human kinetic contribution uncertain. Assume one tenth the "
        "l06_acy1 dilute alanine coefficients both ways, preserving "
        "the illustrative 100:1 bias at equal unit inputs."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    forward = parameter(0.2 / (U * T), nonnegative=True)
    reverse = parameter(0.002 / (U * U * T), nonnegative=True)
    split = cycle(rate=forward * enzyme * substrate,
                  per_cycle=[move(1, substrate, amino), form(1, acid)], publish_extent=True)
    join = cycle(rate=reverse * enzyme * amino * acid,
                 per_cycle=[move(1, amino, substrate), spend(1, acid)], publish_extent=True)


bound = cell.stock(cytosol, "n2_acetyl_l_ornithine", U)
route = OrnithineSalvage(enzyme=active, substrate=bound, amino=ornithine, acid=acetate)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bound: 0 * U}
