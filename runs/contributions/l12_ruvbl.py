"""Reactome 99 R-HSA-9969856. Human R2TP cryo-EM
doi:10.1038/s41467-018-03942-1 supports single-ring assemblies.
Treat the Reactome dodecamer as a transient substrate. Capture one
RPAP3:PIH1D1 pair and release a spare hexamer on ring separation.
This pulse uses free partners outside the l02_paq prepacked sets.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_dnaaf1 import ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RingExchange(Component):
    source = (
        "Net one ring consumed after immediate second-ring return. Assume 0.25 U/T encounters "
        "at unit ring and dimer amounts, matching DNAAF1 recruitment. "
        "Assume mean 2 T residence before dissociation and a shared "
        "ceiling of 2 ring equivalents per free unit per T."
    )
    free: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    capture = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * free * free * adaptor,
                 per_cycle=[spend(1, free), move(1, adaptor, complexed)],
                 publish_extent=True)
    separate = cycle(rate=release * complexed,
                     per_cycle=[form(1, free), move(1, complexed, adaptor)])


adaptor = cell.stock(cytosol, "rpap3_pih1d1_pair", U)
complexed = cell.stock(cytosol, "r2tp_single_ring", U)
binding = RingExchange(free=ring, adaptor=adaptor, complexed=complexed).named("ruvbl_ringexchange")
parts: tuple[Component, ...] = (binding,)
start: dict[Stock, Quantity] = {adaptor: 0 * U, complexed: 0 * U}
