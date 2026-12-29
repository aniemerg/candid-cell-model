"""Q8N4L2 RHEA:25674. PMID 16365287 supports endolysosomal access.
PMC11702586 reports full-length mammalian-expressed TMEM55A activity
and PI5P signaling in pancreatic alpha cells. Count only competent
enzyme, leaving redox state and expression conditional. Assume access
to the PIP4K product on the same membrane face as TMEM55B. Reuse
its illustrative 1/(U T) low-load rate and shared OCRL allocation.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_pip4p1 import EndosomalFourRemoval, bis, five, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "endosomal_active_pip4p2", U)
parts: tuple[Component, ...] = (
    EndosomalFourRemoval(enzyme=active, substrate=bis, product=five,
                         pi=phosphate_c).named("tmem55a_pi5p_recovery"),
    synthesis(active, 0 * U / T, source="Supply only for a TMEM55A-active context."),
    degradation(active, 0.05 / T, source="Borrow TMEM55B 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
