"""Q6P1L8 and PMID 28892042. Human 39S assembly overview
doi:10.1002/2211-5463.13844 places uL14m in the early cluster
before mL45, with MALSU1 assistance. Resolve one uL14m per
particle. Subsequent MRPL32 reservation is accounting only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_malsu1 import free
from runs.contributions.l03_mrpl45 import early
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class BridgeAssembly(Component):
    source = (
        "Select MALSU1-assisted incorporation. Assume one available "
        "MALSU1 per uL14m-containing intermediate at unit recruitment "
        "slope and release after a lumped 2 T maturation. Ignore other "
        "factors in this interval. No stable free binary pair assumed."
    )
    factor: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=binding * factor * subunit * particle,
                     per_cycle=[move(1, particle, held), spend(1, subunit), spend(1, factor)])
    finish = cycle(rate=release * held,
                   per_cycle=[move(1, held, product), form(1, factor)], publish_extent=True)


message, engaged, precursor = (
    cell.stock(cytosol, "mrpl14_" + name, U) for name in ("mrna", "ribosomes", "precursor")
)
mature = cell.stock(matrix, "free_mrpl14", U)
particle = cell.stock(matrix, "pre_lsu_lacking_mrpl14_mrpl45_mrpl32", U)
held = cell.stock(matrix, "malsu1_mrpl14_pre_lsu", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("mrpl14", precursor, mature)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_mrpl14"),
    BridgeAssembly(factor=free, subunit=mature, particle=particle, held=held, product=early),
    Access(pool=free).named("malsu1_assembly_or_rescue"),
)
# Compare MIEF1 microprotein pairing at matched free MALSU1
# as uL14m enters. Count one MALSU1 and uL14m per held particle.
start.update({s: 0 * U for s in (message, engaged, precursor, mature, particle, held)})
