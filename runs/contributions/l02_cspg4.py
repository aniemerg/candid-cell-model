"""P20908, PMID 9099729. Solid phase assays and rotary shadowing
support direct NG2 core binding to collagen V and VI. Use the
existing matrix patch approximation. Exclusion of talin-linked
integrins from a contacted patch is an effective spatial assumption,
not evidence for identical epitopes. Compare alpha2beta1 engagement
with equal type V trimer and varying type VI tetramer. Include both
contacts in the NG2 total and four VI monomers per VI contact.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col5a1 import cut
from runs.contributions.l02_col6 import secreted
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ng2Contact(MatrixContact):
    source = (
        "Assume a single accessible central domain per surface NG2. "
        "Borrow 1/(U T) capture and 0.5/T release from integrin "
        "contacts without ranking the two collagen affinities."
    )


surface, fifth, sixth = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_cspg4", "cspg4_collagen_v", "cspg4_collagen_vi",
    )
)
parts: tuple[Component, ...] = (
    Ng2Contact(receptor=surface, matrix=cut, bound=fifth).named("ng2_v"),
    Ng2Contact(receptor=surface, matrix=secreted, bound=sixth).named("ng2_vi"),
    Access(pool=surface).named("ng2_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional NG2-positive cell surface delivery."),
    degradation(surface, 0.1 / T, source="Assume free surface NG2 cleared in 10 T on average."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
