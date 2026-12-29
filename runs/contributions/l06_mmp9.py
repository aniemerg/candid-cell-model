"""Compare extracellular MMP9 supply to collagen V turnover at
fixed intermediate pulse and varying active MMP2 or MMP3. Include
both held states in MMP9 totals and each in the matching activator
total. One final prodomain fragment per processed intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col5_turnover import active, mmp2
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l09_mmp3 import active as mmp3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GelatinaseMaturation(MatrixProcessing):
    source = (
        "R-HSA-1604690 PMIDs 7780967 and 1371271. Extracellular "
        "MMP2 or MMP3 performs the final cleavage. Borrow only "
        "the one-enzyme one-precursor template. Assume productive "
        "1 T unit encounter, 2 T processing like MMP2 maturation, "
        "water and metals buffered. Exclude TIMP-bound material."
    )


intermediate, two, three, released = (cell.stock(cytosol, name, U) for name in (
    "extracellular_intermediate_mmp9", "mmp2_intermediate_mmp9",
    "mmp3_intermediate_mmp9", "released_final_mmp9_prodomain",
))
parts: tuple[Component, ...] = (
    *(GelatinaseMaturation(enzyme=e, precursor=intermediate, held=h, mature=active,
                           peptide=released, turnover=0.5 / T).named(label)
      for e, h, label in ((mmp2, two, "mmp2_matures_mmp9"), (mmp3, three, "mmp3_matures_mmp9"))),
    Access(pool=intermediate).named("intermediate_mmp9_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (intermediate, two, three, released)}
