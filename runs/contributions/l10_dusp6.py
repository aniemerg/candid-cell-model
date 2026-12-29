"""Cytosolic MKP3 competes with DUSP7 and nuclear entry for active ERK2.

Q16828 PMID 11432864, purified enzyme and intact ERK2. Tyrosine is
removed first and the phosphothreonine intermediate dissociates.
Approximate the reported twofold initial Tyr over Thr hydrolysis
difference by a twofold turnover difference. No mapping of the measured
specificity constant (3.8e6 per M per s) to cell units. Retain intermediate
in cytosol. Count it once in ERK2 totals and once in bound phosphate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l10_dusp7 import active, erk2
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicErkReset(Component):
    source = (
        "Assume competing sites with equal 1 U affinity scales for "
        "intact substrates. Match the dilute DUSP7 rate at 1 U enzyme. "
        "Each encounter releases one phosphate with water buffered."
    )
    enzyme: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    threonine: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    relative = parameter(0.5, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + dual + threonine)
    remove_y = cycle(rate=_rate * dual,
                     per_cycle=[move(1, dual, threonine), form(1, pi)], publish_extent=True)
    remove_t = cycle(rate=relative * _rate * threonine,
                     per_cycle=[move(1, threonine, plain), form(1, pi)], publish_extent=True)


dusp6 = cell.stock(cytosol, "active_dusp6", U)
single = cell.stock(cytosol, "erk2_phosphothreonine_only", U)
reaction = CytosolicErkReset(enzyme=dusp6, dual=active, threonine=single, plain=erk2, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(dusp6, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(dusp6, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {dusp6: 1 * U, single: 0 * U}
