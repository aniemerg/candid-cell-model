"""Q2Q1W2. PMID 28430184 reports LIN41-dependent p53 ubiquitination
during neural differentiation in mouse stem cells. Borrow this link
for an optional developmental cohort only. Assume newly translated
monomers are accessible before pairing in l06_rpl26. No turnover of
nuclear promoter-competent sets or developmental outcome inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_rpl26 import chain
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "cytosolic_active_trim71", U)
tagged = cell.stock(cytosol, "trim71_tagged_p53_chain", U)
occupied = cell.stock(cytosol, "proteasome_p53_chain", U)
products = cell.stock(cytosol, "p53_chain_peptide_equivalents", U)
# Borrow l09_spop 1/(U² T) commitment with a precharged donor package
# per chain. Count these states once, dimers twice and nuclear sets four
# times against cumulative translation. Keep synthesis with l06_rpl26.
parts: tuple[Component, ...] = (
    Tagging(ligase=active, donor=donor, client=chain, tagged=tagged).named("trim71_p53"),
    Access(pool=chain).named("p53_chain_access"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_p53_chain"),
    Process(bound=occupied, free=free, products=products).named("process_p53_chain"),
    synthesis(active, 0 * U / T, source="Conditional developmental pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime as for TRIM3."),
)
start: dict[Stock, Quantity] = {active: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U}
