"""Q9ULK0 PMID 38060673 reports GABA binding and non-ionotropic
responses in adult mouse hippocampus. PMID 39052831 cautions against
inferring direct ligand-driven ion passage. Count accessible sites on
anchored postsynaptic receptors in an optional human comparison.
Assume D-serine (doi:10.1038/s41401-025-01696-3) competes at the same
sites. Use equal illustrative 1 U midpoints and 1 T residence without
a concentration mapping. Retain bound ligands over each encounter.
Compare GABA available to GAT3 and GABAA with fixed bath input and
varying D-serine. Site count remains fixed for this short pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move, share, proportional
from runs.contributions.l08_taut import outside
from runs.contributions.l08_grid2 import outside as d_serine


class DeltaOneOccupancy(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    held_g: Stock = reads_amount(U)
    held_d: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    capture_g = cycle(rate=association * free * gaba,
                      per_cycle=[move(1, free, held_g), spend(1, gaba)], publish_extent=True)
    return_g = cycle(rate=release * held_g, per_cycle=[move(1, held_g, free), form(1, gaba)])
    capture_d = cycle(rate=association * free * serine,
                      per_cycle=[move(1, free, held_d), spend(1, serine)])
    return_d = cycle(rate=release * held_d, per_cycle=[move(1, held_d, free), form(1, serine)])


free = cell.stock(cytosol, "surface_grid1_sites", U)
held_g = cell.stock(cytosol, "grid1_gaba", U)
held_d = cell.stock(cytosol, "grid1_d_serine", U)
reaction = DeltaOneOccupancy(
    free=free,
    held_g=held_g,
    held_d=held_d,
    gaba=outside,
    serine=d_serine,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    free: 0 * U,
    held_g: 0 * U,
    held_d: 0 * U,
}
