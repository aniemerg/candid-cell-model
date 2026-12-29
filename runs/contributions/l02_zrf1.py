"""PMID 28242756. RPS6 and ZRF1 share S6 kinase input.

Use S6K1 and Ser47 from biochemical work. Transfer the direction of
p16 induction in mouse fibroblasts to an optional responsive human
cohort only. No assumption of direct promoter binding. Track one
cytosolic ZRF1 pulse with rapid nuclear equilibration of the product.
Do not equate the mark with nuclear import or cell state commitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_bdnf_s6 import active
from runs.contributions.l06_mir24 import message
from runs.contributions.l06_s6k1_series import AdditionalSite
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Zrf1Transfer(AdditionalSite):
    source = "PMID 28242756. Borrow S6K1 effective RPS6 transfer scale for Ser47."


class P16Response(Component):
    source = (
        "Assume one potential message per finite transcription allotment, "
        "including nucleotide costs, maturation and export. Assume 2 T "
        "mean delivery at unit marked ZRF1. Basal message remains separate."
    )
    regulator: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    induction = parameter(0.5 / (U * T), nonnegative=True)
    deliver = cycle(rate=induction * regulator * reserve,
                    per_cycle=[move(1, reserve, transcript)], publish_extent=True)


free = cell.stock(cytosol, "responsive_zrf1", U)
marked = cell.stock(cytosol, "responsive_zrf1_pser47", U)
reserve = cell.stock(nucleus, "inducible_p16ink4a_transcription_allotment", U)
parts: tuple[Component, ...] = (
    Zrf1Transfer(active=active, substrate=free, product=marked, atp=atp_c, adp=adp_c),
    P16Response(regulator=marked, reserve=reserve, transcript=message),
)
# Vary S6K1 with matched miR-24. Compare new p16. Free plus marked
# is fixed. Reserve plus free, engaged and miR-bound messages is fixed.
start: dict[Stock, Quantity] = {free: 0 * U, marked: 0 * U, reserve: 0 * U}
