"""CPX-2653 and PMID 18794151 identify the partners of the human
SNIP1 RNA stability module. Resolve matched inventory in l04_snapc_rna
into a finite BCLAF1 pulse, shared nuclear Pinin and matched SNW1 and
THRAP3. Treat this as reversible availability of all four components
for assembly with SNIP1. No pairwise interaction or order assumed.

At fixed Pinin and SNIP1 replace preassembled sets with component
pulses. Vary BCLAF1 to compare CCND1 reaching export, Pinin retained
by CtBP1 and CDH1 occupancy. Count one BCLAF1 and one Pinin per
matched set, complete complex and protected CCND1. Keep the existing
Pinin supply and free turnover. Other partners closed for this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_snapc_rna as r
from runs.contributions.l07_pnn import pnn
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BclafAllocation(Component):
    source = "Use 1 T at unit partners and 2 T release as in the subsequent SNIP1 contact."
    bclaf: Stock = reads_amount(U)
    pinin: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(0.5 / T, nonnegative=True)
    reserve = cycle(rate=capture * bclaf * pinin * rest,
                    per_cycle=[spend(1, bclaf), spend(1, pinin), spend(1, rest), form(1, matched)])
    release = cycle(rate=exchange * matched,
                    per_cycle=[form(1, bclaf), form(1, pinin), form(1, rest), spend(1, matched)])


free = cell.stock(nucleus, "available_bclaf1", U)
rest = cell.stock(nucleus, "matched_snw1_thrap3", U)
parts: tuple[Component, ...] = (
    Access(pool=r.partners).named("bclaf1_sets_access"),
    BclafAllocation(bclaf=free, pinin=pnn, rest=rest, matched=r.partners),
)
start: dict[Stock, Quantity] = {free: 0 * U, rest: 0 * U}
