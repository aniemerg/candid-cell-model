"""Human-GEM 2.2.0 MAR05907 and MAR05923, P82251 and Q07837.
PMC7159911 supports human b0,+AT-rBAT assembly. PMC126296
supports exchange of basic and neutral amino acids. Use the GEM
glycine pairing with lysine or arginine under inward cation drive.
No sodium cotransport. Assume fixed voltage and rapid countercharge.

Treat the biotinidase bath as luminal in this optional epithelial
context. Compare lysine delivery to SLC25A29 and cytosolic glycine
charging after equal extracellular biocytin pulses with varied rBAT
assembly. Each net lysine gain costs one glycine returned to bath.
Count biocytin-bound lysine and matrix lysine in the balance.
Arginine uptake competes for these cycles and supplies ARG1. The
sum of both uptake extents equals glycine returned by this branch.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_rbat_arg import arginine, bath as arg_out
from runs.contributions.l03_btd import lysine as bath
from runs.contributions.l03_grin1 import glycine as released
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l11_rbat import surface


class RbatGlycine(Component):
    source = (
        "Match rBAT arginine/leucine dilute scale 0.5/(U² T). "
        "Assume equal 1 U competition midpoints for external basic "
        "amino acids and 1 U internal glycine scale. Treat leucine "
        "counterflow as dilute or absent for this comparison. "
        "No additional carrier supply or loss."
    )
    carrier: Stock = reads_amount(U)
    lys: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    lys_inside: Stock = reads_amount(U)
    arg_inside: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * carrier * neutral / (half + neutral) / (half + lys + arg)
    import_lys = cycle(rate=_rate * lys,
                       per_cycle=[move(1, lys, lys_inside), move(1, neutral, returned)], publish_extent=True)
    import_arg = cycle(rate=_rate * arg,
                       per_cycle=[move(1, arg, arg_inside), move(1, neutral, returned)], publish_extent=True)


route = RbatGlycine(carrier=surface, lys=bath, arg=arg_out, lys_inside=lys_c,
                    arg_inside=arginine, neutral=glycine, returned=released)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
