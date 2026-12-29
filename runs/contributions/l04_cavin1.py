"""Partition some productive Pol I into PTRF-assisted termination.

Q6NZI2 GO:0006363 IDA 487931. Mouse and yeast paused-complex release
assays (PMID 10589839) motivate an explicit terminal complex. Assume
one quarter of the pooled productive inventory is accessible at any time,
TTF-I implicit. Both routes return the same polymerase and one precursor
per completion. This optional nuclear cohort excludes caveolar protein.
Use 1/T encounter at unit available amounts and 0.5 T bound residence,
shorter than the 2 T mean lumped basal completion time. Neither fraction
nor timing was measured. Conserve the supplied release factor over 4 T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l07_sl1 as pol
from runs.nuclear_inventory import cell, nucleus


class TerminalRelease(Component):
    source = "Q6NZI2. Only polymerase diverted from basal completion can enter assisted release."
    factor: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    accessible = parameter(0.25, within=(0, 1))
    encounter = parameter(1 / (U * T), nonnegative=True)
    clearance = parameter(2 / T, nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(productive, capacity=ceiling * productive, grant=proportional)
    dock = cycle(
        rate=encounter * factor * accessible * productive,
        per_cycle=[spend(1, productive), spend(1, factor), form(1, bound)],
    )
    finish = cycle(
        rate=clearance * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, factor), form(1, precursor)],
        publish_extent=True,
    )


factor = cell.stock(nucleus, "available_ptrf", U)
bound = cell.stock(nucleus, "ptrf_terminal_pol_i", U)
release = TerminalRelease(
    factor=factor, productive=pol.productive, bound=bound, free=pol.pol1_free, precursor=pol.pre_rrna,
)
parts: tuple[Component, ...] = (release,)
# No added nuclear pulse by default. Endogenous partition is unknown.
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
