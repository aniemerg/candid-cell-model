"""P58397. PMID 16611630 reports COMP EGF-repeat binding and
zinc-dependent cleavage. Select free extracellular pentamers at
permissive pH with sufficient Zn and water. Compare collagen II
pairing and matrilin recruitment. Count one pentamer per bound
complex. In products count four intact chains plus one residual
fragment in scaffold and its partner fragment in released.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_comp import active as pentamer
from runs.contributions.l09_nid1_elane import NidogenProcessing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CompProcessing(NidogenProcessing):
    source = (
        "Assume a single committed cut renders the pentamer ineligible "
        "for intact assembly. Site and residual affinity unresolved. "
        "Borrow nidogen capture 1/(U T) and completion 0.2/T with "
        "one enzyme per occupied pentamer."
    )


enzyme, bound, scaffold, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "matrix_mature_adamts12", "adamts12_comp", "cleaved_comp_scaffold", "released_comp_fragment",
))
parts: tuple[Component, ...] = (
    CompProcessing(enzyme=enzyme, substrate=pentamer, bound=bound,
                   residual=scaffold, released=released),
    Access(pool=enzyme).named("matrix_adamts12_access"),
    synthesis(enzyme, 0 * U / T, source="Optional mature extracellular delivery."),
    degradation(enzyme, 0.1 / T, source="Borrow ADAMTS5 matrix lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
