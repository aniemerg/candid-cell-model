"""Compare MMP1 collagen fragment production as free MMP3 varies.
Only unoccupied 42 kDa MMP1 can mature here. During processing,
count one MMP1 and one MMP3 per complex. One peptide per conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mmp1 import active
from runs.contributions.l06_mmp1 import partial
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l09_mmp3 import active as mmp3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenaseMaturation(MatrixProcessing):
    source = (
        "R-HSA-1592297 and PMID 2176865. Select MMP3 processing of "
        "partially active extracellular MMP1 to the full 41 kDa form. "
        "Omit slower direct processing of the intact zymogen. Assume "
        "1/(U T) capture and 2 T processing like MMP3 on intermediate "
        "MMP9. Buffer water and catalytic metals."
    )


held = cell.stock(cytosol, "mmp3_partial_mmp1", U)
released = cell.stock(cytosol, "released_final_mmp1_prodomain", U)
parts: tuple[Component, ...] = (
    CollagenaseMaturation(enzyme=mmp3, precursor=partial, held=held, mature=active,
                          peptide=released, turnover=0.5 / T),
)
start: dict[Stock, Quantity] = {held: 0 * U, released: 0 * U}
