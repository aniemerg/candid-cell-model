"""R-HSA-5679206. PMID 20059746 connects local MTMR3 activity
to constitutive autophagosome formation in mammalian cells.
Assume access to unoccupied PI3P on the ER initiation patch.
MTMR14 already processes loaded patches separately. Client and
incorporated lipid stay untouched. VPS34 can reuse released PI.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_pi3p import pi3p, pi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LocalPiRecovery(Component):
    source = (
        "Borrow MTMR14 1/(U T) low-load hydrolysis coefficient. "
        "Buffer water and release one soluble phosphate per lipid."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    clear = cycle(rate=activity * enzyme * signal,
                  per_cycle=[move(1, signal, lipid), form(1, phosphate)], publish_extent=True)


active = cell.stock(cytosol, "initiation_patch_mtmr3", U)
parts: tuple[Component, ...] = (
    LocalPiRecovery(enzyme=active, signal=pi3p, lipid=pi, phosphate=phosphate_c),
    Access(pool=pi3p).named("initiation_pi3p_access"),
    synthesis(active, 0 * U / T, source="Optional local activity pulse as for MTMR14."),
    degradation(active, 0.1 / T, source="Borrow 10 T patch-associated lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
