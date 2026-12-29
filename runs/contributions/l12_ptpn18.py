"""Q99952 GO:0004725. doi:10.1038/cr.2014.99, HER2 phosphopeptide
structures and cellular dephosphorylation assays support Y1248 as a
PTPN18 substrate. The generic non-membrane annotation alone does not
identify a client. Follow one accessible tail on each active receptor
equivalent. No claim about all HER2 sites or receptor disposal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailTurnover(Component):
    source = (
        "Assume sustained receptor activity in a preassembled pulse, "
        "with both tail states kinase competent. Trans phosphorylation "
        "depends on the total active cohort and accessible free tails. "
        "Match hazards at 1 U kinase, ATP and phosphatase on a 1 T scale. "
        "Hydrolysis releases phosphate without regenerating ATP."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    writing = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    write = cycle(rate=writing * (free + marked) * free * atp,
                  per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * enzyme * marked,
                  per_cycle=[move(1, marked, free), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_ptpn18", U)
free = cell.stock(cytosol, "active_her2_y1248", U)
marked = cell.stock(cytosol, "active_her2_py1248", U)
exchange = TailTurnover(enzyme=enzyme, free=free, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume supply balances loss at one active U.")
loss = degradation(enzyme, 0.1 / T, source="Borrow PTPN13 model lifetime of 10 T.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Add a phosphorylated pulse for the comparison. Receptor renewal omitted over 4 T.
start: dict[Stock, Quantity] = {enzyme: 1 * U, free: 0 * U, marked: 0 * U}
