"""PMID 19275936 identifies LAMB3 engagement. PMID 18200062
reports dose-dependent enhancement of collagen IV binding to
laminin-332 in a solid-phase assay. Model a skin junction with
one accessible alpha112 patch and ECM1a retention during contact.
The order of binding and patch exclusion are assumptions.

Compare type VII anchoring and integrin access at fixed secreted
laminin and variable ECM1a. Both network-bound states count one
node and one laminin each. Count one ECM1a per decorated laminin,
free of the network or attached. Use shared matrix allocations.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col7_iv import BasementAnchor, node
from runs.contributions.l02_laminin332 import secreted
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SkinMatrixContact(BasementAnchor):
    source = (
        "Borrow type VII encounter and 10 T retention scales. "
        "Assume half the capture rate without ECM1a, testing direction "
        "only. Release collagen before ECM1a dissociates."
    )


free, decorated, direct, enhanced = states = tuple(cell.stock(cytosol, label, U) for label in (
    "matrix_ecm1a", "ecm1a_laminin332", "laminin332_iv112", "ecm1a_laminin332_iv112",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("ecm1a_access"),
    Access(pool=decorated).named("ecm1a_ln332_access"),
    SkinMatrixContact(dimer=free, network=secreted, bridge=decorated).named("ecm1a_lamb3"),
    SkinMatrixContact(dimer=secreted, network=node, bridge=direct,
                      capture=0.5 / (U * T)).named("ln332_iv_direct"),
    SkinMatrixContact(dimer=decorated, network=node, bridge=enhanced).named("ln332_iv_ecm1a"),
    synthesis(free, 0 * U / T, source="Conditional extracellular ECM1a supply."),
    degradation(free, 0.05 / T, source="Assume unbound mean lifetime twice contact duration."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
