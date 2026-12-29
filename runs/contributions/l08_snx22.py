"""Optional access of soluble SNX22 to an existing PI3P-bearing patch.

Q96L94 rows 619504 (ISS, vesicle membrane), 897988 (IBA, lipid binding).
PMID 17400918 reports weak human SNX22 binding to a short-chain PI3P
analogue by NMR (Kd about 1 mM). Neither the membrane affinity nor access
to ULK-associated membranes follows from that experiment. Supply the
accessible fraction explicitly to explore the overlap hypothesis.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l09_pi3p import pi3p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Snx22Binding(Component):
    source = (
        "Assume one PI3P per PX pocket, unavailable to patch loading until "
        "release. Use a 1 T dwell and illustrative weak binding (effective "
        "Kd 10 U, about 9% occupancy at 1 U free lipid before allocation). "
        "No molarity conversion. Allow two accessible PI3P turnovers per T."
    )
    soluble: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.1 / (U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(lipid, capacity=ceiling * lipid, grant=proportional)
    bind = cycle(
        rate=association * soluble * lipid,
        per_cycle=[spend(1, soluble), spend(1, lipid), form(1, occupied)],
        publish_extent=True,
    )
    release = cycle(
        rate=departure * occupied,
        per_cycle=[spend(1, occupied), form(1, soluble), form(1, lipid)],
        publish_extent=True,
    )


soluble = cell.stock(cytosol, "accessible_snx22", U)
occupied = cell.stock(cytosol, "snx22_bound_pi3p", U)
binding = Snx22Binding(soluble=soluble, lipid=pi3p, occupied=occupied)
parts: tuple[Component, ...] = (binding,)
# No added probe by default. Count occupied in both the SNX22 and PI balances.
start: dict[Stock, Quantity] = {soluble: 0 * U, occupied: 0 * U}
