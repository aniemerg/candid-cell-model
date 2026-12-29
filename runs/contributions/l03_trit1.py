"""R-HSA-6787567, Q9H3H1 PMIDs 24126054 and 24901367. Follow a
matrix Ser(UCN) cohort through A37 isopentenylation and METTL8 C32
methylation (doi:10.1038/s41467-021-27905-1). Select the favored
order without requiring these marks on all SARS2 clients. Assume
other maturation complete. Matrix DMAPP supply remains unknown.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mettl8 import active as mettl8, sam, sah
from runs.contributions.l03_pus1_ser import free
from runs.contributions.l03_rars2 import ppi
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineLoop(Component):
    source = (
        "Borrow cytosolic TRIT1 and matrix METTL8 dilute coefficients. "
        "Resolve i6A37 directly without requiring subsequent thiolation. "
        "Buffer Mg and protons."
    )
    writer: Stock = reads_amount(U)
    methylase: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    prenylated: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    dmapp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=first * writer * bare * dmapp,
                     per_cycle=[move(1, bare, prenylated), spend(1, dmapp), form(1, ppi)],
                     publish_extent=True)
    methylate = cycle(rate=second * methylase * prenylated * sam,
                      per_cycle=[move(1, prenylated, ready), move(1, sam, sah)],
                      publish_extent=True)


active = cell.stock(matrix, "active_trit1", U)
dmapp = cell.stock(matrix, "dimethylallyl_diphosphate", U)
early = cell.stock(matrix, "trna_ser_ucn_before_i6a37", U)
middle = cell.stock(matrix, "trna_ser_ucn_i6a37", U)
parts: tuple[Component, ...] = (
    SerineLoop(writer=active, methylase=mettl8, bare=early, prenylated=middle, ready=free,
               dmapp=dmapp, ppi=ppi, sam=sam, sah=sah),
    synthesis(active, 0.1 * U / T, source="Balance unit matrix activity."),
    degradation(active, 0.1 / T, source="Borrow cytosolic TRIT1 lifetime of 10 T."),
)
# Compare SARS2 loading at matched serine with different DMAPP.
# PPi extent minus SAH extent on this branch counts i6A-only intermediates.
start: dict[Stock, Quantity] = {active: 1 * U, dmapp: 0 * U, early: 0 * U, middle: 0 * U}
