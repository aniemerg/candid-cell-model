"""GP-P14635-1905448. Matrix cyclin B1:CDK1 marks complex I and speeds it up.

PMID 24746669 (Wang et al. 2014, Dev Cell, abstract read; human and
mouse cells) finds a fraction of cyclin B1/CDK1 in the mitochondrial
matrix, phosphorylating a cluster of matrix proteins including complex
I subunits. That phosphorylation enhances complex I activity, and
losing it in the relevant subunits impairs complex I. Mitochondria
targeted cyclin B1/CDK1 raised respiration, oxygen consumption and ATP
production, which the paper reads as cells meeting the energy demand of
the G2/M transition.

The cell already builds and activates the kinase: l06_ireb2 holds the
active cyclin B1:CDK1 pair and l10_cak_cdk1_ccnb1 makes it through
Thr161, with many cytosolic and nuclear substrates. Complex I is in
l10_complex_i, with and without NDUFA7, oxidizing NADH and adding four
proton-motive equivalents per NADH. Nothing connected the two.

Here a fraction of the active pair crosses into the matrix, where it
phosphorylates assembled complex I, spending matrix ATP, and the marked
enzyme oxidizes NADH at twice the rate. A lumped phosphatase returns
it. Both the NDUFA7-free and NDUFA7-bound forms are marked, each
keeping its own lifetime.

What another component sees. During a mitotic kinase pulse, matrix
NADH falls faster, more drive reaches ATP synthase and the carriers
that spend it, and more ubiquinol reaches complex III. The matrix
kinase is kinase taken out of the cytosolic pool that l01 and l09
substrates use, so the same pulse cannot do both at once. Faster
turnover also means faster wear in l03_n_module_salvage, although that
module reads the unmarked forms only, so marked enzyme is exempt there
and the salvage demand is understated.

Cyclin B1:CDK1 starts empty in l06_ireb2, so the default cell is
unchanged. Kinase units are conserved across the cytosolic and matrix
pools. Complex I is conserved across marked and unmarked forms less
retirement. The identity of the marked subunits, the stoichiometry of
sites per complex and the matrix phosphatase are not resolved.
Implemented, not executed.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l10_complex_i import core, stable
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import gradient, phosphate, ubiquinol, ubiquinone
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MatrixKinaseEntry(Component):
    source = (
        "PMID 24746669 for a matrix fraction of the active pair; it "
        "reports no rate or fraction. Assumed: entry 0.05/T and return "
        "0.45/T, so a tenth of the active pair is in the matrix at "
        "steady state, a minority fraction as the paper describes. "
        "Import is written as reversible for want of a measured route; "
        "a presequence-independent entry is unresolved. No ATP is "
        "charged for the crossing."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(0.05 / T, nonnegative=True)
    exit_matrix = parameter(0.45 / T, nonnegative=True)
    enter = cycle(rate=entry * outside, per_cycle=[move(1, outside, inside)], publish_extent=True)
    leave = cycle(rate=exit_matrix * inside, per_cycle=[move(1, inside, outside)])


class ComplexIMarking(Component):
    source = (
        "PMID 24746669 gives the direction and the dependence on the "
        "kinase; it gives no site count or rate. Assumed: one lumped "
        "transfer per complex at 1/(U U T) in kinase and enzyme, the "
        "encounter scale used for the other kinase steps in this cell, "
        "and one ATP per complex, a lower bound for a cluster of sites. "
        "Removal 0.25/T by an unidentified matrix phosphatase, whose "
        "amount is absorbed, as in l10_nos3_s1177. The kinase is read "
        "and retained."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp / (1 * U + atp),
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, plain), form(1, pi)], publish_extent=True)


class MarkedEntry(Component):
    source = (
        "Same chemistry as the l10_complex_i turnover: one NADH and one "
        "oxidized Q per event, four gradient equivalents, borrowed from "
        "the Beard cardiac model as that module records. Assumed twice "
        "its 1/(U U T) low-substrate coefficient: the paper reports "
        "enhanced activity and impairment without the sites but no "
        "factor, and two is the scale used for the other activating "
        "mark in this cell, l10_nos3_s1177. Catalyst retained."
    )
    marked: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(marked, capacity=ceiling * marked, grant=proportional)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * marked * reduced * q,
        per_cycle=[spend(1, reduced), spend(1, q), form(1, oxidized),
                   form(1, qh2), form(4, drive)],
        publish_extent=True,
    )


inside = cell.stock(matrix, "matrix_ccnb1_cdk1", U)
marked_core = cell.stock(matrix, "phospho_complex_i_without_a7", U)
marked_stable = cell.stock(matrix, "phospho_complex_i_with_a7", U)
parts: tuple[Component, ...] = (
    MatrixKinaseEntry(outside=pair, inside=inside).named("l03b_ccnb1_cdk1_matrix_entry"),
    ComplexIMarking(kinase=inside, plain=core, marked=marked_core, atp=atp_m, adp=adp_m,
                    pi=phosphate).named("l03b_complex_i_marking_without_a7"),
    ComplexIMarking(kinase=inside, plain=stable, marked=marked_stable, atp=atp_m, adp=adp_m,
                    pi=phosphate).named("l03b_complex_i_marking_with_a7"),
    MarkedEntry(marked=marked_core, reduced=nadh, oxidized=nad, q=ubiquinone, qh2=ubiquinol,
                drive=gradient).named("l03b_phospho_complex_i_turnover_without_a7"),
    MarkedEntry(marked=marked_stable, reduced=nadh, oxidized=nad, q=ubiquinone, qh2=ubiquinol,
                drive=gradient).named("l03b_phospho_complex_i_turnover_with_a7"),
    degradation(marked_core, 0.2 / T, source="As the unmarked form without NDUFA7 in l10_complex_i."),
    degradation(marked_stable, 0.1 / T, source="As the unmarked form with NDUFA7 in l10_complex_i."),
)
# The active pair, NADH, Q, drive and matrix ATP keep their owners'
# policies. Illustrative: pulse cyclin B1:CDK1 and compare NADH, drive
# and ATP output with the matrix entry rate at its value and at zero.
start: dict[Stock, Quantity] = {inside: 0 * U, marked_core: 0 * U, marked_stable: 0 * U}
