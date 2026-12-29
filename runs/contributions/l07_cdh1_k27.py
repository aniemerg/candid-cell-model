"""Developmental CDH1 promoter memory after PRC2 release.

R-HSA-9764932, PMC2493371. Human occupancy and a repressive K27 mark
are associated. Borrow this direction for the conditional developmental
context of l07_cdh1_prc2. Assume one representative H3 tail per promoter
and lump three transfers into a complete trimethylation encounter.
A silent unit carries one promoter and one tail taken from the shared
inventory. Count it once in each balance. Exclude these reserved tails
from bulk reader recruitment. KDM6A access here is a local extrapolation
from core histones (doi:10.1073/pnas.0707292104), with intermediate
states and oxidative cofactors implicit as in runs.methylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_zeb2 import vacant
from runs.contributions.l07_cdh1_prc2 import occupied
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.methylation import kdm6a
from runs.nuclear_inventory import bound2, cell, nucleus, unmarked


class PromoterMemory(Component):
    source = (
        "R-HSA-9764932. Assume complete writing at 0.3/T per tether at "
        "4 U each donor and available sites. Linear donor dependence "
        "approximates rate-limiting first transfer. Borrow KDM6A net "
        "clearance of 0.3/T at 1 U enzyme. Compare equal recruitment "
        "with and without writing after a transient competence window."
    )
    complexed: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    activity = parameter((0.3 / 16) / (U * U * T), nonnegative=True)
    clearing = parameter(0.3 / (U * T), nonnegative=True)
    write = cycle(
        rate=activity * complexed * site * donor,
        per_cycle=[spend(1, complexed), spend(1, site), spend(3, donor),
                   form(1, writer), form(1, silent), form(3, spent)],
        publish_extent=True,
    )
    clear = cycle(
        rate=clearing * eraser * silent,
        per_cycle=[spend(1, silent), form(1, promoter), form(1, site)],
        publish_extent=True,
    )


silent = cell.stock(nucleus, "cdh1_h3k27me3", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=occupied).named("cdh1_writer_access"),
    PromoterMemory(complexed=occupied, writer=bound2, site=unmarked, promoter=vacant,
                   silent=silent, donor=sam, spent=sah, eraser=kdm6a),
)
start: dict[Stock, Quantity] = {silent: 0 * U}
