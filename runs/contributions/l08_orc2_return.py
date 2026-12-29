"""Human-GEM 2.2.0 MAR06302. Choose SLC25A2, Q9BXI2.
PMID 12807890, reconstituted human ORC2, supports both basic
amino acids. Reverse l03_orc2's RHEA:70799 with monocationic
lysine and ornithine. Omit the GEM additional proton: both directions
MAR06301 and MAR06302 list inward H, so combining them verbatim
would move two protons with no net amino acid transfer.

Compare matrix AASS and OTC use when a finite cytosolic lysine
pulse encounters matrix ornithine. Subtract this extent from
l03_orc2 entry to obtain net ornithine import. Each basic amino
acid is conserved across the two compartments. Existing ORC2 supply
and loss cover both directions. SLC25A15 abundance does not set
ORC2 availability.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_orc2_arg import arg_c
from runs.contributions.l03_orc2 import active, inside, outside, lys_c, lysine


class OrnithineExit(Component):
    source = (
        "Reuse ORC2 symmetric 0.4 U ornithine and 0.32 U lysine scales. "
        "Reserve forward demand by l03_orc2 and l08_orc2_arg first. "
        "Use at low load, where this ordering has little effect on reversal. "
        "Equal volumes. Keep forward occupancy aligned with both modules."
    )
    carrier: Stock = reads_amount(U)
    oc: Stock = reads_amount(U)
    om: Stock = reads_amount(U)
    lc: Stock = reads_amount(U)
    lm: Stock = reads_amount(U)
    ac: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ko = parameter(0.4 * U, within=(0.001, 1000))
    kl = parameter(0.32 * U, within=(0.001, 1000))
    _occupied = (oc + ko * ac / (0.4 * U + ac)) / (ko + oc) * lm / (kl + lm)
    _available = carrier * (1 - _occupied)
    exchange = cycle(rate=turnover * _available * om / (ko + om) * lc / (kl + lc),
                     per_cycle=[move(1, om, oc), move(1, lc, lm)], publish_extent=True)


reverse = OrnithineExit(carrier=active, oc=outside, om=inside, lc=lys_c, lm=lysine, ac=arg_c)
parts: tuple[Component, ...] = (reverse,)
start: dict[Stock, Quantity] = {}
