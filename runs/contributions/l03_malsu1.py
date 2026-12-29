"""Q96EH3 PMID 28892042, R-HSA-9937403. Each protected
large subunit carries MALSU1 with L0R8F8 (the MIEF1 upstream
ORF product) and NDUFAB1. Resolve assembly of the pair used
by l03_stall_split. Treat the pair as a reversible reservation
prior to 39S binding, without asserting obligatory order in vivo.
Only l03_mtrfr releases the rescued subunit for translation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mtrfr import scaffold
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class AntiAssociationPair(Component):
    source = (
        "Assume rapid folding after presequence import and "
        "one microprotein per MALSU1. Match the stalled 39S "
        "capture scale at unit partner, with two T residence. "
        "Follow a closed supply pulse without subunit turnover."
    )
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * factor * partner,
                 per_cycle=[move(1, factor, paired), spend(1, partner)], publish_extent=True)
    leave = cycle(rate=off * paired,
                  per_cycle=[move(1, paired, factor), form(1, partner)], publish_extent=True)


precursor = cell.stock(cytosol, "precursor_malsu1", U)
free = cell.stock(matrix, "free_malsu1", U)
partner = cell.stock(matrix, "free_mief1_microprotein", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("malsu1", precursor, free)
parts += (
    AntiAssociationPair(factor=free, partner=partner, paired=scaffold),
    Access(pool=scaffold).named("malsu1_pair_access"),
)
# At matched stalled 55S vary precursor and compare free NDUFAB1
# plus recovered 39S. Count one MALSU1 in free, paired, protected
# or rescue-bound form per imported chain after processing.
start.update({precursor: 0 * U, free: 0 * U, partner: 0 * U})
