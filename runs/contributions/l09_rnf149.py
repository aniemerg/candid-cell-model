"""Optional wild-type BRAF recognition on a cytosolic membrane face.

Q8NC42, PMID 22628551 supports wild-type BRAF binding and
ubiquitin-dependent turnover by RNF149. Assume the KSR-responsive
pulse samples the same membrane. Treat the existing 20 T retirement
as background loss of unbound protein. Capture removes BRAF from
rapid KSR encounters until escape. Compare MEK1 phosphorylation
under matched KSR1 and BRAF input.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_ksr1 import braf
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions import l09_turnover as p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active, bound, tagged, occupied, products = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_active_rnf149", "rnf149_braf", "tagged_braf",
        "proteasome_braf", "braf_peptide_equivalents",
    )
)
# Borrow FEM1A reversible recognition and one-package transfer scales.
# Assume tagged cytosolic kinase releases directly from membrane.
capture = Recognition(free=active, client=braf, complexed=bound, donor=donor,
                      tagged=tagged).named("recognize_braf")
parts: tuple[Component, ...] = (
    capture,
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_braf"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_braf"),
    p.Access(pool=braf).named("ksr_braf_access"),
    p.Access(pool=active).named("rnf149_access"),
    p.Access(pool=bound).named("rnf149_bound_access"),
    synthesis(active, 0 * U / T, source="Optional membrane pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T idle FEM1A lifetime."),
)
# Count bound, tagged, occupied and products with free kinase and
# background loss. Bound holds one RNF149 and occupied one slot.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bound, tagged, occupied, products)}
