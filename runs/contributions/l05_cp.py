"""P00450 GO:0004322, RHEA:11148 gives four Fe(II) per oxygen.
PMID 17541408 supports iron-dependent ferroportin loss of function
in GPI-ceruloplasmin-expressing cells. Assume immediate feedback of
surface Fe(II) on effective export rather than resolving internalization.
The 1 U inhibition scale is a single tracer pulse, not an affinity.
Model the outward face under the existing cytosol bath convention.

Use l01_iron's two Fe per labile cage-load equivalent. Assume ferrous
availability and no proton limitation. Count ions outside individually.
At unit inputs request 0.5 loads/T for export and matching oxidation
of 1 Fe/T. Linear low-supply dependence, not four-body collisions.
Oxygen is a separate external tracer and copper stays with holoenzyme."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_ferritin import iron


class SurfaceFerroxidase(Component):
    source = __doc__
    carrier: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    labile: Stock = reads_amount(U)
    export_rate = parameter(0.5 / (U * T), nonnegative=True)
    oxidation = parameter(0.25 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    export = cycle(
        rate=export_rate * carrier * labile / (1 + inhibition * ferrous),
        per_cycle=[spend(1, labile), form(2, ferrous)], publish_extent=True,
    )
    oxidize = cycle(
        rate=oxidation * holo * ferrous * oxygen,
        per_cycle=[spend(4, ferrous), spend(1, oxygen), form(4, ferric)], publish_extent=True,
    )


carrier = cell.stock(cytosol, "surface_ferroportin", U)
holo = cell.stock(cytosol, "surface_gpi_ceruloplasmin", U)
ferrous = cell.stock(cytosol, "ferrous_outside", U)
ferric = cell.stock(cytosol, "ferric_outside", U)
oxygen = cell.stock(cytosol, "oxygen_outside", U)
reaction = SurfaceFerroxidase(
    carrier=carrier,
    holo=holo,
    ferrous=ferrous,
    ferric=ferric,
    oxygen=oxygen,
    labile=iron,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (carrier, holo,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    carrier: 1 * U,
    holo: 1 * U,
    ferrous: 0 * U,
    ferric: 0 * U,
    oxygen: 1 * U,
}
