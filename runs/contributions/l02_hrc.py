"""Reversible HRC buffering between SERCA2a uptake and RyR2 release.

R03 P23327 rows 209382 (IEA), 209386 (IGI). Rabbit skeletal muscle
ligand blots (PMID 1497654) indicate low affinity. PMID 20807542
describes a high-capacity SR lumen pool. Count accessible binding sites
rather than HRC molecules. Assume independent sites and negligible protein
renewal over one excitation. Direct regulation of either pump or channel
is unresolved. Follow l10_serca in indexing the SR boundary in cytosol.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l10_serca import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReticularBuffer(Component):
    source = (
        "P23327 GO:0140314. Assume half occupancy at 1 U free luminal "
        "calcium, the size of an illustrative store pulse. Set dissociation "
        "twice as fast as l12_cav12 inactivation so bound material can "
        "return during release. No concentration or time calibration."
    )
    reservoir: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(2 / T, nonnegative=True)
    # Accommodate simultaneous unit HRC and RyR2 demands.
    throughput = parameter(4 / T, nonnegative=True)
    access = share(reservoir, capacity=throughput * reservoir, grant=proportional)
    bind = cycle(
        rate=association * reservoir * vacant,
        per_cycle=[spend(1, reservoir), spend(1, vacant), form(1, occupied)],
        publish_extent=True,
    )
    unbind = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, reservoir), form(1, vacant)],
        publish_extent=True,
    )


vacant = cell.stock(cytosol, "sr_hrc_free_sites", U)
occupied = cell.stock(cytosol, "sr_hrc_bound_calcium", U)
buffer = ReticularBuffer(reservoir=stored, vacant=vacant, occupied=occupied)
parts: tuple[Component, ...] = (buffer,)
# Add 1 U vacant sites to a matched SR and conducting-channel pulse.
# Include occupied in both the calcium and binding-site totals. The default
# excludes the additional buffer cohort without assigning endogenous HRC.
start: dict[Stock, Quantity] = {vacant: 0 * U, occupied: 0 * U}
