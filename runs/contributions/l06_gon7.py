"""Vary GON7 against fixed added KEOPS core. Compare t6A availability
for MARS1 and eIF2. One TC-AMP becomes one released AMP per modified
tRNA. Each added pentamer retains one core equivalent and one GON7.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_keops as keops
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gon7Assembly(Component):
    source = (
        "Q9BXV9, PMID 27903914 Fig 3 and PMID 31481669. Count added "
        "LAGE3:OSGEP:TP53RK:TPRKB per catalytic unit, ignoring dimerization. "
        "Assume LAGE3 captures one available GON7 in the cytosolic assay "
        "cohort, 1 T association at 1 U and negligible departure in 4 T. "
        "No localization fraction or nuclear transport inferred. Use the "
        "lower 3x of the reported 3-4x activity contrast on human Lys tRNA "
        "as an illustrative ratio for initiator tRNA. Two unit demands/T "
        "per substrate at reference scale. Keep starting pentamers intact."
    )
    core: Stock = reads_amount(U)
    gon7: Stock = reads_amount(U)
    pentamer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    residual = parameter((2 / 3) / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    carriers = share(substrate, capacity=limit * substrate, grant=proportional)
    donors = share(donor, capacity=limit * donor, grant=proportional)
    assemble = cycle(rate=binding * core * gon7,
                     per_cycle=[move(1, core, pentamer), spend(1, gon7)], publish_extent=True)
    basal = cycle(rate=residual * core * substrate * donor,
                  per_cycle=[move(1, substrate, modified), move(1, donor, amp)], publish_extent=True)


core = cell.stock(cytosol, "keops_core_equivalents", U)
gon7 = cell.stock(cytosol, "available_gon7", U)
assembly = Gon7Assembly(core=core, gon7=gon7, pentamer=keops.active, substrate=keops.substrate,
                        modified=keops.modified, donor=keops.donor, amp=keops.released)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {core: 0 * U, gon7: 0 * U}
