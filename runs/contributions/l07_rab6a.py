"""Intrinsic Rab6A hydrolysis competes with capture of unoccupied TGN patches.

P20340 RHEA:19669. Keep the GDP bound to Rab. Before engagement a
GDP patch returns to RIC1. After BICD2 transit the GDP form stays with
delivered cargo, so hydrolysis cannot duplicate a cargo pulse. Exclude
motor- and GARP-occupied states from spontaneous loss in this window.
No inferred GAP or GDI exchange. The explicit VPS26B cargo still moves
through l11_rab6garp from the endosomal carrier to TGN arrival.

Compare equal resting pulses with and without intrinsic hydrolysis.
Track gross RIC1 exchange (one free GTP per exchange), GARP-dependent
VPS26B arrival and delivery in both nucleotide states. Include held
GARP and loaded motor complexes in total Rab6A. Each hydrolysis releases
one phosphate and exchanges no free GDP. Water and protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ric1 import mobile, resting, delivered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab6Hydrolysis(Component):
    source = (
        "PMID 16332443. Purified Rab6A intrinsic hydrolysis 5e-6/s. "
        "Use 60 s/T as a local illustrative mapping, giving 0.0003/T. "
        "No calibration of traffic rates. Activation and inactivation "
        "operate on one closed Rab cohort over the cargo pulse."
    )
    available: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(0.0003 / T, nonnegative=True)
    reset = cycle(
        rate=turnover * available,
        per_cycle=[move(1, available, inactive), form(1, phosphate)], publish_extent=True,
    )
    finish = cycle(
        rate=turnover * arrived,
        per_cycle=[move(1, arrived, finished), form(1, phosphate)], publish_extent=True,
    )


finished = cell.stock(cytosol, "rab6a_gdp_delivered", U)
start: dict[Stock, Quantity] = {finished: 0 * U}
reset = Rab6Hydrolysis(
    available=mobile, inactive=resting, arrived=delivered, finished=finished, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (reset,)
