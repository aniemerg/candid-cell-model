"""Vary LIN28A in a TUT4-positive cohort and follow DICER1 capture
and duplex supply. Count each held or tailed precursor once. Tailing
has a nucleotide cost but is not itself disposal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_dicer import precursor
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LetSevenDiversion(Component):
    source = (
        "Q9H9Z2 PMID 19703396 and DOI 10.1038/s41594-024-01357-9. "
        "Choose the LIN28A-first route on Dicer-ready pre-let-7, "
        "excluding class II priming. Assume mutually exclusive capture "
        "and one productive LIN28A:TUT4 pair. Pool repeated transfers "
        "as an illustrative ten UMP tail with linear UTP dependence, "
        "one PPi per addition. Release both partners upon completion. "
        "Borrow 1 T unit encounter from Dicer and assume 2 T residence "
        "before spontaneous LIN28A departure from the binary complex."
    )
    hairpin: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    binary: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    leaving: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * hairpin * factor,
                 per_cycle=[move(1, hairpin, binary), spend(1, factor)])
    detach = cycle(rate=release * binary,
                   per_cycle=[move(1, binary, hairpin), form(1, factor)])
    recruit = cycle(rate=capture * binary * enzyme,
                    per_cycle=[move(1, binary, ternary), spend(1, enzyme)])
    extend = cycle(rate=activity * ternary * donor,
                   per_cycle=[move(1, ternary, product), form(1, factor), form(1, enzyme),
                              move(10, donor, leaving)], publish_extent=True)


factor, binary, enzyme, ternary, product = (
    cell.stock(cytosol, name, U) for name in
    ("free_lin28a", "lin28a_pre_let7", "active_tut4", "lin28a_tut4_pre_let7", "oligouridylated_pre_let7")
)
route = LetSevenDiversion(hairpin=precursor, factor=factor, binary=binary, enzyme=enzyme,
                          ternary=ternary, donor=utp, leaving=ppi, product=product)
parts: tuple[Component, ...] = (
    route, Access(pool=precursor).named("pre_let7_access"),
    *(rule for stock, name in ((factor, "lin28a"), (enzyme, "tut4")) for rule in (
        Access(pool=stock).named(name + "_access"),
        synthesis(stock, 0 * U / T, source="Optional cytosolic cohort."),
        degradation(stock, 0.1 / T, source="Borrow free DICER1 lifetime 10 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, binary, enzyme, ternary, product)}
