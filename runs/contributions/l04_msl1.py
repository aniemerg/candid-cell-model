"""PMID 22547026, human fragment structure of MSL1 coiled coil
with two MSL2 RING domains. Transfer 2:2 assembly to a supplemental
nuclear cohort. Assume cooperative loading and stable assembly.
Count two 1:1 functional equivalents, matching the existing MSL2
pair units. Downstream KAT8 occupancy per arm is independent.
Only the complete scaffold has activity. Existing active-pair
supply and loss cover background replacement and retirement.

Replace one initial pair equivalent with one of each monomer.
At matched MSL2 and KAT8:MSL3 vary MSL1 for H2BK34ub and H4K16ac.
Count two MSL1 per scaffold and one per free or KAT8-bound pair
equivalent, including cumulative pair retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_msl2 import msl
from runs.nuclear_inventory import cell, nucleus


class MslScaffold(Component):
    source = "Assume 1 T at unit subunit input for each step as for KAT8 docking. Two arms per event."
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    units: Stock = reads_amount(U)
    pair = parameter(0.5 / (U * T), nonnegative=True)
    load = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=pair * first * first, per_cycle=[spend(2, first), form(1, scaffold)])
    complete = cycle(rate=load * scaffold * second * second,
                     per_cycle=[spend(1, scaffold), spend(2, second), form(2, units)], publish_extent=True)


first, second, scaffold = (
    cell.stock(nucleus, key, U) for key in ("free_msl1", "free_msl2", "msl1_coiled_coil")
)
parts: tuple[Component, ...] = (
    MslScaffold(first=first, second=second, scaffold=scaffold, units=msl),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, scaffold)}
