"""Tie the existing FGF19 pulse to the ITPKB and PIP2 branch.

Compare FLT1 docking and IP3 production with transfer disabled. Count
free, docked and phosphorylated PLCG1 across receptors. One ATP supplies
one effective mark, retaining the occupied FGFR4 complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_fgf19 import occupied
from runs.contributions.l12_flt1 import free, product
from runs.contributions.l10_exchange import atp_c, adp_c


class FgfrFourBranch(Component):
    source = (
        "P22455 RHEA:10596. Vainikka et al. J Biol Chem 1994, Signal "
        "transduction by fibroblast growth factor receptor-4, observed "
        "weak PLC-gamma tyrosine phosphorylation compared with FGFR1. "
        "PMID 17711860 supports FGF19 receptor pairing. Extrapolate "
        "weak PLCG1 coupling to the hepatic pulse as an effective "
        "transfer with implicit docking. Assume 0.1/T at unit ATP and "
        "occupied receptor, one tenth the nominal RAF relay scale. "
        "Reuse l05_fgf19's stable conditional receptor pulse and "
        "l12_flt1 PLCG1 allocation, supply and loss. Buffer protons."
    )
    receptor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * receptor * substrate * atp,
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


route = FgfrFourBranch(receptor=occupied, substrate=free, product=product, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
