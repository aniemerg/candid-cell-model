"""R-HSA-392751. PMIDs 11222639 and 17223356 support L1-ankyrin
binding and beta-IV spectrin-dependent L1 immobilization. Select
an axonal alpha-II/beta-IV tetramer with one accessible anchoring
footprint. Its two beta chains are distinct from cardiac SPTBN4.
Count one polymer contact per available spectrin tetramer.

At fixed L1CAM compare endocytosis and NRCAM capture of shared
ANK3 across opposed L1 inputs. All trans states hold one L1 per
side. Coupled and fixed each hold one ANK3. Both mesh and fixed
reserve one tetramer and one polymer equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l01_l1cam import surface
from runs.contributions.l06_ank3 import ank3
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class L1Contact(BAF45Binding):
    source = (
        "Assume adhesive contact precedes ankyrin capture. Borrow "
        "NRCAM 1/(U T) association and 4 T residence for retained "
        "contacts. Assume reverse-order release over the pulse."
    )


opposed, trans, coupled, tetramer, mesh, fixed = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "opposed_l1cam", "trans_l1cam", "trans_l1cam_ank3", "axonal_sptan1_sptbn4",
        "axonal_beta4_spectrin_actin", "l1cam_ank3_spectrin_actin",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=trans).named("trans_l1cam_access"),
    Access(pool=coupled).named("ank3_l1cam_access"),
    Access(pool=mesh).named("l1cam_mesh_access"),
    *(L1Contact(scaffold=base, partner=client, assembled=product, release=0.25 / T).named(label)
      for base, client, product, label in (
          (surface, opposed, trans, "l1cam_homophilic_contact"),
          (trans, ank3, coupled, "l1cam_ank3_capture"),
          (tetramer, filament, mesh, "l1cam_spectrin_mesh"),
          (coupled, mesh, fixed, "l1cam_immobilization"),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
