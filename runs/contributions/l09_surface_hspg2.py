"""R-HSA-2534240. PMID 9461298 used soluble recombinant MT1 and
MT2 protease constructs. Extrapolate accessibility to perlecan
close to the cell surface and reserve one active unit until
cleavage. Compare MMP15-dependent pro-MMP2 processing and MMP14
pair formation at fixed perlecan, collagen and enzyme abundance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l02_mmp15 import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfacePerlecanCut(CollagenaseThree):
    source = (
        "Match MMP13 on the same core at 1/(U T) capture and 5 T "
        "residence. Keep glycan-bearing fragments as a set per core. "
        "Omit direct cleavage of occupied DAG1 sites."
    )


mt1 = cell.stock(cytosol, "surface_mmp14_perlecan", U)
mt2 = cell.stock(cytosol, "surface_mmp15_perlecan", U)
fragments = cell.stock(cytosol, "matrix_mt_mmp_perlecan_fragment_sets", U)
parts: tuple[Component, ...] = (
    Access(pool=surface).named("surface_mmp15_access"),
    *(SurfacePerlecanCut(free=e, substrate=perlecan, held=h, product=fragments).named(label)
      for label, e, h in (("perlecan_mt1", monomer, mt1), ("perlecan_mt2", surface, mt2))),
)
# Add both held states and recovered fragment sets to the perlecan total.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mt1, mt2, fragments)}
