"""P25929, PMID 35165283 NPY-Y1 inhibitory G protein coupling
and PMID 16687037 differential PYY recognition. Keep intact NPY
and PYY as competitors. Exclude weak truncated PYY binding in the
low exposure limit. DPP4 still provides PYY(3-36) to Y2.

At fixed dense-core NPY discharge vary DPP4 and compare Y1 versus
Y2 exchange. Count one ligand and one receptor in each complex,
including alternative Y4 occupancy in each ligand total. Exchange
uses one GTP and releases GDP without consuming either ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_npy import npy, y2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Y1Exchange(y2.Y2Coupling):
    source = (
        "Use the same shared Gi2 representative and 1/(U² T) "
        "coupling as Y2. Borrow 1 U occupancy and 1 T residence "
        "for both intact ligands without inferred selectivity."
    )


free = cell.stock(cytosol, "surface_npy1r", U)
bound_n = cell.stock(cytosol, "npy_1_36_bound_npy1r", U)
bound_p = cell.stock(cytosol, "pyy_1_36_bound_npy1r", U)
parts: tuple[Component, ...] = (
    *(Y1Exchange(ligand=ligand, receptor=free, complex_=held, inactive=y2.resting,
                 switched=y2.active, donor=y2.gtp, displaced=y2.gdp).named(name)
      for ligand, held, name in ((npy, bound_n, "npy_y1"), (y2.released, bound_p, "pyy_y1"))),
    Access(pool=free).named("surface_y1_access"),
    synthesis(free, 0 * U / T, source="Optional mature Y1 supply."),
    degradation(free, 0.05 / T, source="Assume free lifetime of twenty ligand residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound_n, bound_p)}
