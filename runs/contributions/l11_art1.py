"""Surface ART1 competes with ENPP5 for a finite external NAD pulse.

Compare CD73 substrate supply and extracellular nicotinamide. Each
modified alpha7-beta1 retains one ADP-ribose in this short pulse.
No extracellular product enters cytosolic salvage directly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_enpp5 import nad
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleEctoTransfer(Component):
    source = (
        "P52961 RHEA:19149 PMID 18939989 mouse myotube ART1 expression "
        "and alpha7 integrin context. Assume one available arginine on "
        "each stable surface heterodimer and outward-facing GPI-linked "
        "human ART1, excluding the SR pool. Borrow ENPP5 unit-input "
        "rate and assume access to two donor pools/T. H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(donor, capacity=limit * donor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * donor * acceptor,
                 per_cycle=[move(1, donor, released), move(1, acceptor, modified)], publish_extent=True)


active, receptor, marked, nam = (
    cell.stock(cytosol, name, U) for name in (
        "surface_active_art1", "surface_itga7_itgb1", "surface_adpr_itga7_itgb1", "nicotinamide_outside",
    )
)
parts: tuple[Component, ...] = (
    MuscleEctoTransfer(enzyme=active, donor=nad, acceptor=receptor, modified=marked, released=nam),
    synthesis(active, 0 * U / T, source="Optional differentiated muscle surface pulse."),
    degradation(active, 0.05 / T, source="Borrow ENPP5 surface lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, receptor, marked, nam)}
