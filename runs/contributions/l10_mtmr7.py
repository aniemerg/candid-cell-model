"""Q9Y216 RHEA:12316. Conditional MTMR7 at a cytosolic membrane face.

PMID 12890864 supports mouse MTMR7 turnover of PI3P and a soluble
inositol bisphosphate. Test access to the human early endosomal
fraction as a localization assumption, with negligible soluble competitor.
Omit MTMR9 stimulation observed on the soluble substrate. The available
PI3P from INPP4A also supports KIF16B docking and late patch formation.
Return lipid to the same PI pool recycled after SAC2 action.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_inpp4a import product
from runs.contributions.l11_inpp5f import cleared
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyPiRemoval(Component):
    source = (
        "Borrow MTMR6 dilute PI3P hazard 0.2/T at unit enzyme. "
        "Only unbound lipid is exposed. One Pi released per lipid "
        "returned. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * substrate,
                   per_cycle=[move(1, substrate, plain), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "early_endosome_accessible_mtmr7", U)
parts: tuple[Component, ...] = (
    EarlyPiRemoval(enzyme=active, substrate=product, plain=cleared, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional membrane-accessible cohort."),
    degradation(active, 0.05 / T, source="Borrow MTMR6 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
