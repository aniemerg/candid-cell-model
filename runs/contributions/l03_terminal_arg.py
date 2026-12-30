"""R-HSA-5389857. Choose a cognate Arg codon just before the
canonical stop of l03_gfm1. The catalytic center belongs to the
assembled mitochondrial 55S, not to a separate free protein. Input
includes mRNA and a P-site peptidyl-tRNA. R-HSA-5389845 PMID 19524667. Resolve free
ternary complex before docking. Omit rejection and proofreading.
R-HSA-5419269 and P43897 support TSFM-driven GDP release. Follow
R-HSA-5419268 for displacement upon GTP rebinding. P43897 also
describes retention through hydrolysis, an alternative left out here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions.l03_gfm1 import before
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_rars2 import loaded
from runs.contributions.l03_yars2 import factor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FactorExchange(Component):
    source = "One TSFM per spent TUFM. Borrow GFM1 unit binding scale. Bound TSFM protected."
    enzyme: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    open_pair: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    recharge = cycle(rate=k * incoming * open_pair,
                     per_cycle=[move(1, open_pair, ready), spend(1, incoming), form(1, enzyme)],
                     publish_extent=True)
    exchange = cycle(rate=k * enzyme * spent,
                     per_cycle=[move(1, spent, open_pair), spend(1, enzyme), form(1, nucleotide)],
                     publish_extent=True)


class TerminalTransfer(Component):
    source = (
        "R-HSA-5389842, TUFM Gene 7284. One GTP upon successful accommodation, "
        "water and protons buffered. No extra ATP or GTP for peptide "
        "transfer. Match unit GFM1 times for each stage."
    )
    waiting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    accommodated: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    chemistry = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=capture * carrier * charged * gtp,
                    per_cycle=[move(1, charged, ternary), spend(1, gtp), spend(1, carrier)],
                    publish_extent=True)
    again = parameter(1 / (U * T), nonnegative=True)
    repeat = cycle(rate=again * ready * charged,
                   per_cycle=[move(1, charged, ternary), spend(1, ready)],
                   publish_extent=True)
    dock = cycle(rate=again * waiting * ternary,
                 per_cycle=[move(1, waiting, docked), spend(1, ternary)], publish_extent=True)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * docked,
                      per_cycle=[move(1, docked, accommodated), form(1, spent), form(1, pi)],
                      publish_extent=True)
    transfer = cycle(rate=chemistry * accommodated,
                     per_cycle=[move(1, accommodated, product)], publish_extent=True)


waiting = cell.stock(matrix, "terminal_arg_open_a_site_55s", U)
ternary = cell.stock(matrix, "tufm_gtp_arg_trna", U)
docked = cell.stock(matrix, "terminal_arg_tufm_gtp_55s", U)
accommodated = cell.stock(matrix, "terminal_arg_accommodated_55s", U)
tsfm = cell.stock(matrix, "active_tsfm", U)
spent = cell.stock(matrix, "tufm_gdp", U)
ready = cell.stock(matrix, "tufm_gtp", U)
pair = cell.stock(matrix, "tufm_tsfm", U)
# Niu PMID 35579278 EV2 Tab3 row 4339 median 209000 total copies
# per primary hepatocyte n=3, active U and ploidy unknown. Mathieson
# PMID 29449567 Data 2 row 5096 mean 74.641 and 74.09 h in
# nondividing hepatocytes. Assume 10 min/T for free TSFM only.
loss = 0.693147 / (74.3655 * 6 * T)
parts: tuple[Component, ...] = (
    TerminalTransfer(waiting=waiting, charged=loaded, carrier=factor, gtp=gtp, spent=spent, ready=ready,
                     pi=phosphate, ternary=ternary, accommodated=accommodated, docked=docked, product=before),
    FactorExchange(enzyme=tsfm, spent=spent, open_pair=pair, nucleotide=gdp, incoming=gtp, ready=ready).named("terminal_arg_factorexchange"),
    Access(pool=tsfm).named("tsfm_access"),
    synthesis(tsfm, loss * (1 * U), source="Balance unit free exchange factor."),
    degradation(tsfm, loss, source="Hepatocyte half-life proxy above."),
    Access(pool=loaded).named("matrix_arginyl_trna_access"),
    # Reuse here and sequestration by MTG2 in l03_mtg2_tufm both draw on
    # the GTP-loaded factor.
    Access(pool=ready).named("tufm_gtp_access"),
)
# With limiting GTP one TUFM:TSFM pair withholds one exchange
# factor from GDP release. Each ready TUFM already holds its GTP.
# At fixed waiting cohort vary RARS2. Each ternary diverts
# one charged Arg from generic extension until GFM2 recycling.
# Both tRNAs remain on the same particle during peptide transfer.
start: dict[Stock, Quantity] = {
    ternary: 0 * U, docked: 0 * U, waiting: 0 * U, accommodated: 0 * U, tsfm: 1 * U, spent: 0 * U, pair: 0 * U, ready: 0 * U,
}


# Human TSFM (UniProtKB P43897, GO:0005759 mitochondrial matrix, ISS) supplies FactorExchange.
# Human mitochondrial elongation factor Ts participates in nucleotide exchange on TUFM.
# Consider the free matrix factor before binding TUFM. Matrix placement is inferred from
# conserved function. Reactome R-HSA-5419269, PMID 27677415.
# Supply one free exchange factor. TUFM engagement and GDP release remain separate. Add one
# matrix maturation delay after entry.
# Reviewed UniProtKB transit-peptide annotation supports a precursor. Assume shared TOM,
# TIM23-PAM and MPP processing following Reactome R-HSA-1299478.
# Human Protein Atlas hepatocytes, ENSG00000123297, 2 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 325/400 T from the UniProt chain length. Select TSFM in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "TSFM", tsfm, location="matrix", route="entry_mature",
    resident=True, residues=325, ncpm=2.0, precursor=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
