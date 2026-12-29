"""Compete with PI3KC3 recruitment for the same active ULK1 cohort.

R03 Q96PU5 GO:0061630. Human cell starvation experiments PMC5166502
support NEDD4L-dependent ULK1 ubiquitylation and proteasomal loss.
Use only the released, active ULK1 pool. Shielding during PI3KC3
association is an assumption. Count ULK1 units only after commitment,
leaving the other initiation partners outside the tracked balance.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_ulk import kinase
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


ligase = cell.stock(cytosol, "active_nedd4l", U)
tagged = cell.stock(cytosol, "tagged_ulk1", U)
busy = cell.stock(cytosol, "proteasome_ulk1", U)
products = cell.stock(cytosol, "ulk1_peptide_equivalents", U)
# Borrow the generic 1/(U² T) transfer law, absorbing the HECT relay and
# chain formation into one donor package. At 0.1 U ligase and 1 U donor
# initial commitment matches the replaced 0.1/T hazard. Falling donor
# availability can then uncouple ULK1 synthesis and loss.
tagging = Tagging(ligase=ligase, donor=donor, client=kinase, tagged=tagged).named("tag_ulk1")
parts: tuple[Component, ...] = (
    tagging,
    synthesis(ligase, 0.01 * U / T, source="Assume supply maintaining 0.1 U active NEDD4L."),
    degradation(ligase, 0.1 / T, source="Assume 10 T ligase lifetime."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_ulk1"),
    Process(bound=busy, free=free, products=products).named("process_ulk1"),
)
# Kinase + recruited + tagged + busy + products increases only by ULK1
# assembly. Compare PI3P formation at fixed starting lipid and site pulse.
start: dict[Stock, Quantity] = {ligase: 0.1 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U}
