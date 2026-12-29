"""An optional GCAP1 cohort regulates membrane RetGC1.

P43080 GO:0008048. Functional metal exchange work (PMID 17545152)
supports activation by Mg-loaded GCAP1 and inhibition upon calcium
binding at EF4. Track this one regulatory calcium per molecule with
other metal sites buffered. Closed sensor pulse, no claim of retinal
identity for the rest of the cell. Assume rapid interaction of the
activating form with RetGC1 and omit basal flux and residual activity.
At 1 U calcium assume 1 T capture and release times. At 1 U active
sensor and GTP assume 1/T catalytic turnover, matching the NPR1 scale."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_cyclase import gtp, cgmp
from runs.contributions.l05_dtd1 import ppi


class RetinalCyclase(Component):
    source = __doc__
    sensor: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    cyclase: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    cgmp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    inhibit = cycle(
        rate=binding * calcium * sensor,
        per_cycle=[spend(1, calcium), spend(1, sensor), form(1, inhibited)],
    )
    restore = cycle(
        rate=release * inhibited,
        per_cycle=[spend(1, inhibited), form(1, calcium), form(1, sensor)],
    )
    produce = cycle(
        rate=turnover * cyclase * sensor * gtp,
        per_cycle=[spend(1, gtp), form(1, cgmp), form(1, ppi)], publish_extent=True,
    )


sensor = cell.stock(cytosol, "activating_gcap1", U)
inhibited = cell.stock(cytosol, "ef4_ca_gcap1", U)
cyclase = cell.stock(cytosol, "membrane_retgc1", U)
reaction = RetinalCyclase(
    sensor=sensor,
    inhibited=inhibited,
    cyclase=cyclase,
    calcium=calcium,
    gtp=gtp,
    cgmp=cgmp,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (cyclase,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    sensor: 0 * U,
    inhibited: 0 * U,
    cyclase: 1 * U,
}
