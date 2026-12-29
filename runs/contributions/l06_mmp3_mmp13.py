"""R-HSA-1604752. Compare collagen II turnover as MMP3 and MMP14
compete for proMMP13. Keep both prodomain pieces separate from the
MMP14 branch. Their difference counts the 50 kDa species alone.
One MMP3 and one MMP13 in each occupied complex.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_mmp13 import InitialProcessing, Maturation, active, precursor
from runs.contributions.l09_mmp3 import active as mmp3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StromelysinProcessing(InitialProcessing):
    source = (
        "PMID 8576151 reports a distinct 50 kDa human intermediate "
        "with stromelysin. Assume 1/(U T) encounter and 2 T cleavage "
        "as for MMP3 on partial MMP1. Buffer water and metals."
    )


held, intermediate, first, final = states = tuple(
    cell.stock(cytosol, "extracellular_mmp13_by_mmp3_" + label, U)
    for label in ("bound", "50kda", "first_piece", "final_piece")
)
parts: tuple[Component, ...] = (
    StromelysinProcessing(enzyme=mmp3, precursor=precursor, held=held, mature=intermediate,
                          peptide=first, turnover=0.5 / T),
    Maturation(precursor=intermediate, product=active, piece=final).named("mmp13_from_50kda"),
    Access(pool=precursor).named("prommp13_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
