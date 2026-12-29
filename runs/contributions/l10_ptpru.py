"""PTPRU limits p120 access to PTPRK and PTPRM.

Q92729 has a historical phosphatase assignment. PMID 32591542
Fig. 5, MCF10A interaction and phosphorylation data plus structural
evidence favor substrate protection by a pseudophosphatase. Model
reversible shielding of the existing junctional phospho-CTNND1 tracer
without phosphate release. Include bound in both receptor and p120
totals, and retain the single pTyr in the complex.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l09_cbll1 import phosphop120
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionShield(Component):
    source = (
        "Assume a single docking equivalent per surface receptor, "
        "association at 1/(U T) and residence 1 T to compete with "
        "junctional reset. Only unbound receptor is replaced. "
        "No quantitative affinity or direct site specificity inferred."
    )
    available: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * available * adaptor,
                 per_cycle=[move(1, available, occupied), spend(1, adaptor)], publish_extent=True)
    unbind = cycle(rate=dissociation * occupied,
                   per_cycle=[move(1, occupied, available), form(1, adaptor)], publish_extent=True)


free = cell.stock(cytosol, "junction_available_ptpru", U)
bound = cell.stock(cytosol, "junction_ptpru_phospho_ctnnd1", U)
reaction = JunctionShield(available=free, adaptor=phosphop120, occupied=bound)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=free).named("ptpru_access"),
    synthesis(free, 0.1 * U / T, source="Assume balanced maturation at 1 U free junctional receptor."),
    degradation(free, 0.1 / T, source="Illustrative mean free lifetime 10 T."),
)
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U}
