"""Finite pyrimidine exchange links headgroup activation to matrix RNA.

R03 Q96CQ1 rows 603206 and 603209 (IDA). PMID 25320081 Fig 4B and
Fig 6, human SLC25A36 proteoliposomes. Internal CMP supports CTP entry,
and uniport was weak. Choose 1:1 net exchange under a matrix CTP sink,
omitting uniport, competing nucleotides and electrogenic costs. The
reported 0.02/min CTP self-exchange rate is assay specific and is not
used as a CMP counterexchange rate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixPyrimidineSupply(Component):
    source = (
        "Model one cytidine incorporation per eligible nascent RNA end, "
        "assuming POLRMT availability and buffered other substrates. "
        "Choose nominal 1 T exchange and incorporation times at unit stocks "
        "and a shared 2/T cytosolic CTP ceiling. No transcript identity."
    )
    carrier: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    outside_ctp: Stock = reads_amount(U)
    inside_ctp: Stock = reads_amount(U)
    outside_cmp: Stock = reads_amount(U)
    inside_cmp: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(outside_ctp, capacity=ceiling * outside_ctp, grant=proportional)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    swap = cycle(
        rate=transport * carrier * outside_ctp * inside_cmp,
        per_cycle=[spend(1, outside_ctp), spend(1, inside_cmp),
                   form(1, inside_ctp), form(1, outside_cmp)],
        publish_extent=True,
    )
    add = cycle(
        rate=activity * polymerase * inside_ctp * ends,
        per_cycle=[spend(1, inside_ctp), spend(1, ends), form(1, extended), form(1, diphosphate)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a36", U)
polrmt = cell.stock(matrix, "active_polrmt", U)
ctp_m = cell.stock(matrix, "ctp", U)
cmp_m = cell.stock(matrix, "cmp", U)
cmp_c = cell.stock(cytosol, "cmp", U)
ends = cell.stock(matrix, "rna_ends_awaiting_c", U)
extended = cell.stock(matrix, "rna_ends_plus_c", U)
route = MatrixPyrimidineSupply(carrier=active, polymerase=polrmt, outside_ctp=ctp,
                               inside_ctp=ctp_m, outside_cmp=cmp_c, inside_cmp=cmp_m,
                               ends=ends, extended=extended, diphosphate=ppi)
parts: tuple[Component, ...] = (route, *(
    part for enzyme in (active, polrmt) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced matrix arrival at 1 U."),
        degradation(enzyme, 0.05 / T, source="Illustrative 20 T functional lifetime."),
    )
))
# Compare a 1 U CMP counter-pulse against no counter-substrate.
# Matrix CTP plus extended ends counts imported cytidine equivalents.
start: dict[Stock, Quantity] = {
    active: 1 * U, polrmt: 1 * U, ctp_m: 0 * U, cmp_m: 1 * U,
    cmp_c: 0 * U, ends: 1 * U, extended: 0 * U,
}
