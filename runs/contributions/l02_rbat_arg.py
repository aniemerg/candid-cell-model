"""Q07837. Reuse assembled SLC3A1:SLC7A9, including surface loss.

PMC126296 reports trans-stimulation of arginine entry by internal
leucine in reconstituted b0,+AT. Apply this direction to apical
heteromers under inward arginine drive only. Interpret the finite
CAT bath as the same external space in this comparison, without
assigning basolateral localization. Buffer countercharge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l08_cat1 import bath
from runs.contributions.l11_lat2 import leucine, outside_leu
from runs.contributions.l11_rbat import surface


class RbatArginine(Component):
    source = (
        "Borrow rBAT cystine dilute rate per paired light-chain site. "
        "One leucine leaves per arginine. Assume low simultaneous "
        "occupancy so competition enters via leucine depletion only."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=uptake * carrier * outside * neutral,
                     per_cycle=[move(1, outside, inside), move(1, neutral, returned)],
                     publish_extent=True)


parts: tuple[Component, ...] = (
    RbatArginine(carrier=surface, outside=bath, inside=arginine, neutral=leucine, returned=outside_leu),
)
# Vary heavy chain at fixed SLC7A9. Compare arginase and LAT2-dependent
# completion. Exchange conserves each amino acid summed over both sides.
start: dict[Stock, Quantity] = {}
