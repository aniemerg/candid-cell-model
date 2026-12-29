"""Q8TEA7. Human FERRY structure, Molecular Cell 83 (2023) 1856–1871,
Fig 1B, resolves two PPP1R21, two CRYZL1 and four GATD1 per core.
Treat that core as one input. Assume one TBCK and one C12orf4 per
complete cohort since neither was resolved. Omit putative GAP activity.
Assume assembly at 1/T at unit partners and 2 T residence as for
RNA capture in l06_ferry. Only available particles disassemble.
Trace TBCK across free, assembled and MDH2-localizing particles after
a conditional subunit pulse. No replenishment on this short interval."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import share, proportional
from runs.contributions.l06_ferry import ferry


class FerryAssembly(Component):
    source = __doc__
    core: Stock = reads_amount(U)
    tbck: Stock = reads_amount(U)
    fy3: Stock = reads_amount(U)
    ferry: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ferry, capacity=ceiling * ferry, grant=proportional)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=binding * core * tbck * fy3,
        per_cycle=[spend(1, core), spend(1, tbck), spend(1, fy3), form(1, ferry)],
        publish_extent=True,
    )
    dissociate = cycle(
        rate=release * ferry,
        per_cycle=[spend(1, ferry), form(1, core), form(1, tbck), form(1, fy3)],
    )


core = cell.stock(cytosol, "ferry_fy2_fy4_fy5_core", U)
tbck = cell.stock(cytosol, "free_tbck", U)
fy3 = cell.stock(cytosol, "free_c12orf4", U)
reaction = FerryAssembly(
    core=core,
    tbck=tbck,
    fy3=fy3,
    ferry=ferry,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    core: 0 * U,
    tbck: 0 * U,
    fy3: 0 * U,
}
