"""Monoubiquitination of the ANKRD13 readers lets tagged EGFR reach the coated pit.

Q8IZ07 and its family, PMID 22298428 (Tanno et al. 2012, Mol Biol Cell, human
HeLa cells): EGF makes ANKRD13A, 13B and 13D bind K63-ubiquitinated EGFR
directly through their UIMs, and that binding is inhibited when the readers
themselves become monoubiquitinated in a UIM-dependent way, so their activity
is regulated by their own ubiquitination. The UniProt PTM line reads:
monoubiquitinated, inhibits interaction with ubiquitinated EGFR.

l09_ankrd13b and l09_ankrd13d hold the two surface readers that withhold the
K63-tagged EGFR of l12_spry2 from epsin-dependent internalization in
l09_epsin_egfr, and both were restricted to the unmodified protein. Add the
modified state. A charged UBE2D package of l09_uba1 carries the ubiquitin,
which returns to the free pool of l09_uba6 when the mark is removed. So
marking the readers hands cargo back to epsin, and it draws on the same
charged E2 as the ligases that tag that cargo in the first place.

Both reader cohorts are optional and start at zero, so the default cell is
unchanged. At a fixed tagged EGFR pulse compare internalized receptor across
reader inputs with the marking rate on and off. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_ankrd13b import free as ankrd13b
from runs.contributions.l09_ankrd13d import free as ankrd13d
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UimMarking(Component):
    source = (
        "PMID 22298428 for the mark, its UIM dependence and the loss of "
        "binding. No ligase, rate or site is reported, so a charged UBE2D "
        "package stands for the donor and the ligase is absorbed in the "
        "coefficient, as for coupled monoubiquitination. Borrow 1/(U T) "
        "transfer from the other readers of this cell and assume a 5 T "
        "mark lifetime with the deubiquitinase unidentified. Assume only "
        "the free reader is marked, since the UIM is occupied while it "
        "holds cargo, and that one mark is enough to block binding. Loss "
        "of the protein while marked is not resolved: it keeps no "
        "first-order loss of its own, which protects it briefly."
    )
    reader: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.2 / T, nonnegative=True)
    mark = cycle(rate=transfer * reader * donor,
                 per_cycle=[move(1, reader, marked), move(1, donor, discharged)],
                 publish_extent=True)
    erase = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, reader), form(1, ub)], publish_extent=True)


# Each reader keeps its declaration, start, policy, supply and loss in its own
# file. The marked forms are declared and drawn only here.
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, reader in (("ankrd13b", ankrd13b), ("ankrd13d", ankrd13d)):
    marked = cell.stock(cytosol, "monoub_" + label, U)
    parts += (
        UimMarking(reader=reader, donor=charged, discharged=e2, marked=marked,
                   ub=ubiquitin).named("l09_" + label + "_uim_marking"),
        Access(pool=marked).named("l09_monoub_" + label + "_access"),
    )
    start[marked] = 0 * U
# Each reader is free, bound to cargo or marked, and each marked unit carries
# one ubiquitin that returns to the free pool.
