"""A cytosolic carotene pulse supplies competing retinal routes.

Compare retinoate formation by ALDH1A3 and retinol recovery by RDH11
at varying oxygen. Count remaining carotene twice for the C20 balance.
Each cleavage consumes one O2 and supplies two aldehyde oxygens.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CentralCleavage(Component):
    source = (
        "Q9HAY6 RHEA:32887, PMID 24668807 dioxygenase stoichiometry. "
        "PMID 17951468 recombinant human BCO1 carotene Km 6 micromolar. "
        "Use l10_aldh1a3 retinoid scale 10 micromolar/U. Assume available "
        "all-trans substrate, iron-loaded sites, 1 U oxygen midpoint and "
        "0.5 cleavages/T per site, giving one retinal/T at saturation "
        "without converting the reported mass-specific activity."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _capacity = turnover * enzyme * oxygen / (1 * U + oxygen)
    cleave = cycle(rate=_capacity * substrate / (0.6 * U + substrate),
                   per_cycle=[spend(1, substrate), spend(1, oxygen), form(2, aldehyde)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_bco1", U)
carotene = cell.stock(cytosol, "all_trans_beta_carotene", U)
reaction = CentralCleavage(enzyme=active, substrate=carotene, oxygen=oxygen, aldehyde=retinal)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Conditional carotene-processing tissue cohort."),
    degradation(active, 0.05 / T, source="Borrow illustrative ALDH1A3 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, carotene: 0 * U}
