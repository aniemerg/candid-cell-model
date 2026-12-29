"""Reactome R-HSA-9836927. Human reconstituted complex PMC2742846.

One existing degradosome unit represents a SUPV3L1 dimer plus PNPT1
trimer. Select a finite partial duplex cohort. Follow a 20-nt strand
with accessible 3-prime end, retaining its shorter partner separately.
Lengths are accounting assumptions. Borrow preferential processing of
the longer strand and ATP dependence. Assume complete separation before
phosphorolysis, with the enzyme retained until fragment release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_matrix_decay import enzyme
from runs.contributions.l03_rexo2 import four
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DuplexProcessing(Component):
    source = (
        "Assume four ATP hydrolyses per short duplex opening, an effective "
        "expense with unknown coupling. Borrow one T per stage at unit "
        "substrates and enzyme from GRSF1. Linear phosphate dependence "
        "approximates repeated single-base steps at low phosphate. Each "
        "of 16 phosphorolyses releases one NDP. Ledger counts total NDP "
        "without assigning individual nucleotides to free metabolic pools."
    )
    complex_free: Stock = reads_amount(U)
    duplex: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    opening = parameter(1 / (U * U * T), nonnegative=True)
    processing = parameter(1 / (U * T), nonnegative=True)
    unwind = cycle(
        rate=opening * complex_free * duplex * atp,
        per_cycle=[spend(1, complex_free), spend(1, duplex), spend(4, atp),
                   form(1, engaged), form(1, partner), form(4, adp), form(4, pi)],
        publish_extent=True,
    )
    shorten = cycle(
        rate=processing * engaged * pi,
        per_cycle=[spend(1, engaged), spend(16, pi), form(16, released),
                   form(1, tail), form(1, complex_free)], publish_extent=True,
    )


class ExposedStrandProcessing(Component):
    source = (
        "R-HSA-9836585 supplies the short product class. Use phosphorolysis "
        "per PMC2742846 for PNPT1 chemistry. Choose a displaced 12-nt "
        "partner with no secondary structure, accessible without another "
        "helicase cycle. Assume half the effective capture rate of the "
        "preferred long strand at unit ATP. At unit Pi shorten twice as "
        "fast for half the number of cuts."
    )
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ndp: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    turnover = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * partner,
        per_cycle=[spend(1, enzyme), spend(1, partner), form(1, bound)],
    )
    release = cycle(
        rate=turnover * bound * pi,
        per_cycle=[spend(1, bound), spend(8, pi), form(8, ndp), form(1, enzyme), form(1, short)],
        publish_extent=True,
    )


duplex, engaged, partner, ndp, bound = (
    cell.stock(matrix, name, U) for name in (
        "partial_duplex_for_supv3l1", "pnpt1_on_opened_strand",
        "displaced_matrix_rna_partner", "duplex_ndp_equivalents", "pnpt1_on_short_partner",
    )
)
route = DuplexProcessing(complex_free=enzyme, duplex=duplex, engaged=engaged, partner=partner,
                         tail=four, released=ndp, atp=atp_m, adp=adp_m, pi=phosphate)
other = ExposedStrandProcessing(enzyme=enzyme, partner=partner, bound=bound,
                                pi=phosphate, ndp=ndp, short=four)
# One fully processed duplex gives 24 NDP equivalents and two four-base ends.
parts: tuple[Component, ...] = (route, other)
start: dict[Stock, Quantity] = {
    duplex: 0 * U, engaged: 0 * U, partner: 0 * U, ndp: 0 * U, bound: 0 * U,
}
