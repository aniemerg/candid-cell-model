"""Q9BRJ2, PMID 33602856. Resolve one human mL45 at the
large subunit exit tunnel. Count a membrane-competent cohort
only. Choose mL45 before MRPL32 for bookkeeping. Neither the
order nor a separate OXA1L turnover rate follows from structure.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_afg3l2 import scaffold
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class ExitTunnelAssembly(Component):
    source = (
        "Assume presequence import as for TFAM and rapid folding. "
        "One T joining at unit partner and stable incorporation "
        "through MTERF4 processing and translation."
    )
    subunit: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * subunit * precursor,
                 per_cycle=[move(1, precursor, assembled), spend(1, subunit)], publish_extent=True)


message, engaged, cargo = (
    cell.stock(cytosol, "mrpl45_" + label, U) for label in ("mrna", "ribosomes", "precursor")
)
mature = cell.stock(matrix, "free_mrpl45", U)
early = cell.stock(matrix, "pre_lsu_lacking_mrpl45_mrpl32", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("mrpl45", cargo, mature)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_mrpl45"),
    ExitTunnelAssembly(subunit=mature, precursor=early, assembled=scaffold),
)
# Vary message at fixed early particles and MRPL32. Follow free
# mature MRPL32 and MT-CO1 output. Each processed L45 leader
# corresponds to a free or incorporated chain in this cohort.
start.update({s: 0 * U for s in (message, engaged, cargo, mature, early)})
