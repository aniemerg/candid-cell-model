"""R-HSA-2533965. PMID 9461298 shows nidogen cleavage by
activated recombinant MT-MMPs. Assume equivalent access to
soluble NID1 near the cell surface. At fixed surface enzyme
amounts compare nidogen available for intact laminin complexes
and MMP15 available for pro-MMP2 processing.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l02_mmp15 import surface
from runs.contributions.l12_laminin111 import nidogen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceNidogenCut(CollagenaseThree):
    source = (
        "Borrow surface perlecan capture 1/(U T) and 5 T residence. "
        "Return one enzyme per NID1 fragment set. Keep cut locations "
        "unspecified and restrict cleavage to free linker."
    )


mt1 = cell.stock(cytosol, "surface_mmp14_nidogen", U)
mt2 = cell.stock(cytosol, "surface_mmp15_nidogen", U)
fragments = cell.stock(cytosol, "matrix_mt_mmp_nidogen_fragment_sets", U)
parts: tuple[Component, ...] = (
    *(SurfaceNidogenCut(free=e, substrate=nidogen, held=h, product=fragments).named(label)
      for label, e, h in (("nid1_mt1", monomer, mt1), ("nid1_mt2", surface, mt2))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mt1, mt2, fragments)}
