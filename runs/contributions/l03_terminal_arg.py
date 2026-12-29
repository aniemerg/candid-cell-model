"""R-HSA-5389857. Choose a cognate Arg codon just before the
canonical stop of l03_gfm1. The catalytic center belongs to the
assembled mitochondrial 55S, not to a separate free protein. Input
includes mRNA and a P-site peptidyl-tRNA. Reserve TUFM and its GTP
with the aminoacyl-tRNA only upon delivery. Assume rapid nucleotide
exchange after correct decoding, omitting rejection and proofreading.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gfm1 import before
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_rars2 import loaded
from runs.contributions.l03_yars2 import factor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TerminalTransfer(Component):
    source = (
        "TUFM Gene 7284. One GTP upon successful accommodation, "
        "water and protons buffered. No extra ATP or GTP for peptide "
        "transfer. Match unit GFM1 times for each stage."
    )
    waiting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    accommodated: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    chemistry = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=capture * waiting * carrier * charged * gtp,
                    per_cycle=[move(1, waiting, accommodated), spend(1, charged),
                               move(1, gtp, gdp), form(1, pi)], publish_extent=True)
    transfer = cycle(rate=chemistry * accommodated,
                     per_cycle=[move(1, accommodated, ready)], publish_extent=True)


waiting = cell.stock(matrix, "terminal_arg_open_a_site_55s", U)
accommodated = cell.stock(matrix, "terminal_arg_accommodated_55s", U)
parts: tuple[Component, ...] = (
    TerminalTransfer(waiting=waiting, charged=loaded, carrier=factor, gtp=gtp, gdp=gdp,
                     pi=phosphate, accommodated=accommodated, ready=before),
    Access(pool=loaded).named("matrix_arginyl_trna_access"),
)
# At fixed waiting cohort vary RARS2. Each accommodation diverts
# one charged Arg from generic extension until GFM2 recycling.
# Both tRNAs remain on the same particle during peptide transfer.
start: dict[Stock, Quantity] = {waiting: 0 * U, accommodated: 0 * U}
