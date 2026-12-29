"""R-HSA-1592398. Compare collagen I left for LOX as free MMP10
varies with TIMP2 at fixed extracellular proMMP8 pulse. Count both
proteases in the processing complex. Each later complex holds one
MMP8 and one collagen trimer. Weight released bundles 3:1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l02_mmp1 as matrix
from runs.contributions.l02_mmp10 import active as ten
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class NeutrophilCollagenaseProcessing(MatrixProcessing):
    source = (
        "PMID 8631328 human proMMP8 activation by MMP10 in one "
        "step. Assume unit encounter at 1/(U T) and 2 T maturation "
        "as for MMP3 on MMP1. Buffer water and catalytic metals."
    )


class CollagenaseTwo(matrix.InterstitialCollagenase):
    source = (
        "MMP8 P22894 type I collagen substrate. Borrow MMP1 unit "
        "capture, 2 T opening and release, and 1 T per chain as "
        "a matched comparison. No relative efficiency inferred."
    )


precursor, held, peptide, active, bound, opened, once, twice = states = tuple(
    cell.stock(cytosol, "extracellular_mmp8_" + label, U)
    for label in ("intact", "on_mmp10", "prodomain", "active", "bound", "opened", "once", "twice")
)
parts: tuple[Component, ...] = (
    NeutrophilCollagenaseProcessing(enzyme=ten, precursor=precursor, held=held,
                                    mature=active, peptide=peptide, turnover=0.5 / T),
    CollagenaseTwo(enzyme=active, substrate=matrix.collagen, bound=bound, open_helix=opened,
                   once=once, twice=twice, long=matrix.long, short=matrix.short),
    Access(pool=active).named("extracellular_mmp8_access"),
    degradation(active, 0.05 / T, source="Borrow free MMP1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
