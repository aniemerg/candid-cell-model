"""Q9NPC2 RHEA:29463. doi:10.1152/physiol.00029.2011 describes
TASK1:TASK3 heterodimers and the more acidic TASK3 inhibition range.
Follow the same short surface K efflux interval as l08_task1.
Count both channels as K selective. External proton binding is
rapid with negligible depletion of the shared buffer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l08_task1 as one
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TaskThree(Component):
    source = (
        "Borrow TASK1 pairing and open permeability, double pairing "
        "coefficient for unlike chains by random mixing. Assume both "
        "sensors must be free with a fourfold higher H midpoint per "
        "TASK3 sensor. No absolute pH calibration."
    )
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _one = (1 * U) / (1 * U + protons)
    _three = (4 * U) / (4 * U + protons)
    same = cycle(rate=pairing * third * third, per_cycle=[spend(2, third), form(1, paired)])
    combine = cycle(rate=2 * pairing * third * first,
                    per_cycle=[spend(1, first), spend(1, third), form(1, mixed)])
    leak = flow(source=inside, target=outside,
                rate=permeability * inside * _three * (paired * _three + mixed * _one),
                publish_total=True)


chains, paired, mixed = (
    cell.stock(cytosol, name, U) for name in (
        "available_kcnk9", "surface_task3_dimer", "surface_task1_task3",
    )
)
route = TaskThree(first=one.chains, third=chains, paired=paired, mixed=mixed,
                  protons=one.h_out, inside=one.potassium_in, outside=one.potassium_out)
parts: tuple[Component, ...] = (
    route, Access(pool=one.chains).named("task1_chain_access"),
    Access(pool=chains).named("task3_chain_access"),
    synthesis(chains, 0 * U / T, source="Optional surface-ready cohort."),
    *(degradation(d, 0.1 / T, source="Borrow TASK1 10 T residence.") for d in (paired, mixed)),
)
# At fixed total chains vary TASK3 and compare Na/K pump input.
# One TASK3 per mixed and two per homodimer, including retired units.
start: dict[Stock, Quantity] = {chains: 0 * U, paired: 0 * U, mixed: 0 * U}
