"""Distinguish direct KLK1 conversion from the stromelysin route.
At matched precursor compare collagen V turnover and first minus
final piece counts, including intermediate held by MMP2 or MMP3.
The first complex counts one intact proMMP9 and one MMP3.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_mmp9 import GelatinaseMaturation, intermediate, mmp3
from runs.contributions.l06_prommp9 import precursor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FirstCut(GelatinaseMaturation):
    source = (
        "Reactome R-HSA-1592436. Select MMP3 processing to inactive "
        "86 kDa MMP9 (PMID 1371271). Assume release and recapture "
        "between cuts, so both steps compete for enzyme. Borrow "
        "1/(U T) capture and 2 T cleavage from the final step. "
        "Buffer metals and water."
    )


held = cell.stock(cytosol, "mmp3_intact_prommp9", U)
piece = cell.stock(cytosol, "released_first_mmp9_prodomain", U)
parts: tuple[Component, ...] = (
    FirstCut(enzyme=mmp3, precursor=precursor, held=held, mature=intermediate,
             peptide=piece, turnover=0.5 / T),
    Access(pool=precursor).named("extracellular_prommp9_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, piece: 0 * U}
