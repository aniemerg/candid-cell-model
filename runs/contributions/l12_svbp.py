"""Q8N300. doi:10.1038/s41421-019-0133-7 and
doi:10.1038/s41467-019-11277-8 support active heterodimers.
Resolve cytosolic capture of available nascent chains. Treat SVBP
as retained until loss of assembled enzyme. No secretion or
dissociation over this pulse. Existing active synthesis represents
preassembled background outside the newly supplied chain cohort.

With equal incoming tyrosinated dimers compare soluble and lattice
cleavage as the VASH2 share of loose chains increases under limited
SVBP. Count one SVBP per additional active complex including its
subsequent turnover. Do not supply the same chains as preformed
heterodimers. Only existing catalytic routes release tyrosine.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_vash import enzyme
from runs.contributions.l12_vash2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VasohibinPairing(Component):
    source = __doc__
    partner: Stock = reads_amount(U)
    vash1: Stock = reads_amount(U)
    vash2: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    # Assume equally accessible chains and capture twenty times faster
    # than assembled loss at one U, with two turnover equivalents per T.
    limit = parameter(2 / T, nonnegative=True)
    access = share(partner, capacity=limit * partner, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble_one = cycle(rate=association * partner * vash1, publish_extent=True,
                         per_cycle=[move(1, vash1, first), spend(1, partner)])
    assemble_two = cycle(rate=association * partner * vash2, publish_extent=True,
                         per_cycle=[move(1, vash2, second), spend(1, partner)])


partner = cell.stock(cytosol, "available_svbp", U)
one = cell.stock(cytosol, "nascent_vash1", U)
two = cell.stock(cytosol, "nascent_vash2", U)
parts: tuple[Component, ...] = (
    VasohibinPairing(partner=partner, vash1=one, vash2=two, first=enzyme, second=active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partner, one, two)}
