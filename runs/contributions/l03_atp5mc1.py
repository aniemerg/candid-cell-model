"""P05496. PMC8020751 human ATP synthase c8 ring and roles
of TMEM70 and TMEM242. Select mature subunits supplied from
ATP5MC1 only for this cohort, with alternative precursor genes
outside the pulse. Only intact complex V conducts protons here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mtatp6 import core
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class RotorFormation(Component):
    source = (
        "Represent TMEM70 and TMEM242 assistance as one reusable "
        "capacity pool without specifying their stoichiometry. "
        "Lump progressive ring formation at one ring per T per unit "
        "capacity with 8 U subunits. Assume F1 and peripheral stalk "
        "assembly completes within one T at unit partner inventory."
    )
    machinery: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    association = parameter(0.125 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * machinery * subunit,
        per_cycle=[spend(8, subunit), form(1, ring)], publish_extent=True,
    )
    complete = cycle(
        rate=joining * ring * rest,
        per_cycle=[spend(1, ring), spend(1, rest), form(1, acceptor)], publish_extent=True,
    )


machinery, subunit, ring, rest = (
    cell.stock(matrix, name, U) for name in (
        "tmem70_tmem242_capacity", "mature_atp5mc1", "free_atp_synthase_c8",
        "atp_synthase_f1_stalk_sets",
    )
)
route = RotorFormation(machinery=machinery, subunit=subunit, ring=ring, rest=rest, acceptor=core)
# Closed assembly cohort. Replace initial ATP6/8 acceptor by rest.
# Compare 4 and 8 U mature c at equal RNA. Eight times the sum
# of free rings and cumulative joins counts consumed c subunits.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {machinery: 1 * U, subunit: 0 * U, ring: 0 * U, rest: 0 * U}
