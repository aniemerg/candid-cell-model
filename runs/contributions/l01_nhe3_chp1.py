"""P48764 with Q99653. PMID 35613257: cryo-EM of the human
NHE3-CHP1 complex, one CHP1 on each exchanger chain of the dimer.
The paper describes CHP1 as an obligate partner that promotes NHE3
biosynthetic maturation, surface expression and pH sensitivity.
Di Sole 2009, J Biol Chem, reports more surface NHE3 with more CHP1
and less with CHP1 knockdown in opossum kidney cells.

The NHE3 states in the cell are supplied whole and do not resolve
CHP1. Add the step before them. A newly made CHP1-free exchanger
must take one cytosolic CHP1 to enter the existing internal
reserve, from which SGK2 and Rab8A-MYO5B deliver it to the apical
pool. Precursor that finds no CHP1 is lost. CHP1 supply therefore
sets how much new NHE3 reaches the apical membrane.

CHP1 is the cytosolic pool of l12b_nhe1_chp1, so NHE3 maturation
and surface NHE1 association compete for it. CHP1 stays on the
exchanger. NHE3 has no loss route downstream, so bound CHP1 does not
return, and reserve supplied directly is taken to carry its own.
CHP1 is listed as nuclear. Only the cytosolic pool is counted.

Supply precursor at fixed SGK2 or MYO5B and vary CHP1. Compare
apical NHE3, Na/H exchange and CHP1-associated NHE1. PMID 35579278
EV2 Table 3 row 8437, 4.66e5 hepatocyte CHP1 copies, and PMID
29449567 half-lives 56.3 and 55.1 h set no U or T here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_sgk2 import reserve
from runs.contributions.l09_turnover import Access
from runs.contributions.l12b_nhe1_chp1 import cofactor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CofactorMaturation(Component):
    source = (
        "PMID 35613257 for 1:1 stoichiometry per chain and the "
        "maturation role. No rate is reported. Assumed: 1/(U T) "
        "association as for NHE1 in l12b_nhe1_chp1 and committed "
        "binding, since later NHE3 states do not resolve CHP1. "
        "Folding, glycosylation and exit to the recycling "
        "compartment are lumped into this step. The two structural "
        "Ca2+ on CHP1 are not debited."
    )
    precursor: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    matured: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    mature = cycle(rate=association * precursor * cofactor,
                   per_cycle=[move(1, precursor, matured), spend(1, cofactor)],
                   publish_extent=True)


precursor = cell.stock(cytosol, "nhe3_chp1_free_precursor", U)
parts: tuple[Component, ...] = (
    CofactorMaturation(precursor=precursor, cofactor=cofactor,
                       matured=reserve).named("l01_nhe3_chp1_maturation"),
    Access(pool=precursor).named("l01_nhe3_precursor_access"),
    synthesis(precursor, 0 * U / T, source="Optional new NHE3 chains before CHP1 binding."),
    degradation(precursor, 0.1 / T, source=(
        "Assume a 10 T wait before quality-control loss of CHP1-free "
        "exchanger. Replaceable. Loss of matured NHE3 is not added."
    )),
)
start: dict[Stock, Quantity] = {precursor: 0 * U}
