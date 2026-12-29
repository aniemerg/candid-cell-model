"""Optional follicular epithelial cohort. Supply K75 and K17 together.

Each two incorporated dimers expose one contact in the shared keratin
inventory. Its state can then change between accessible, periplakin-bound
and DSC2-associated. Count two of each chain per added contact across
these states. The original contacts have unspecified composition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FollicularAssembly(Component):
    source = (
        "R03 O95678 90583 (IDA, intermediate filament), 90441 (TAS). "
        "PMID 19587698, human beard follicle pre-medulla contains K17 "
        "and K75 and supports multiple keratin pairings. Select K17 as "
        "one possible type I partner of type II K75. Assume stable 1:1 "
        "dimers. Pool tetramer formation and filament incorporation into "
        "one step. Contact yield and plakin access are hypothetical."
    )
    type_i: Stock = reads_amount(U)
    type_ii: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    contacts: Stock = reads_amount(U)
    # Both stages halve matched unit inputs over 1 T in isolation.
    association = parameter(1 / (U * T), nonnegative=True)
    incorporation = parameter(0.5 / (U * T), nonnegative=True)
    pair = cycle(
        rate=association * type_i * type_ii,
        per_cycle=[spend(1, type_i), spend(1, type_ii), form(1, dimers)],
    )
    expose = cycle(
        rate=incorporation * dimers * dimers,
        per_cycle=[spend(2, dimers), form(1, contacts)], publish_extent=True,
    )


k17 = cell.stock(cytosol, "soluble_krt17", U)
k75 = cell.stock(cytosol, "soluble_krt75", U)
dimer = cell.stock(cytosol, "krt17_krt75_dimer", U)
assembly = FollicularAssembly(type_i=k17, type_ii=k75, dimers=dimer, contacts=accessible)
parts: tuple[Component, ...] = (assembly,)
# Absence of added chains leaves background keratin abundance unspecified.
start: dict[Stock, Quantity] = {k17: 0 * U, k75: 0 * U, dimer: 0 * U}
