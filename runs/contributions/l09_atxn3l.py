"""Q9H3M9. PMID 21118805 isolated Josephin domain comparison
and PMC7344921 Fig S4 tetraubiquitin assays. Use free nuclear
chains only. MINDY2 supplies K48 tetramers and the K63 pulse
competes at one active site. Assume central cleavage followed by
rapid nucleocytosolic mixing of dimers for shared JOSD2 access.
This product split is provisional. No chromatin client assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_ankzf1 import di
from runs.contributions.l09_mindy2 import tetra
from runs.contributions.l09_ube2v1 import chain
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TetraCleavage(Component):
    source = (
        "Equal 1 U competition scales and 1/T turnover, matching "
        "MINDY2 dilute cleavage. No relative specificity inferred. "
        "One hydrolysis yields two dimers of unchanged linkage. "
        "Water buffered. Count four Ub equivalents throughout."
    )
    enzyme: Stock = reads_amount(U)
    k48: Stock = reads_amount(U)
    k63: Stock = reads_amount(U)
    short48: Stock = reads_amount(U)
    short63: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + k48 + k63)
    split48 = cycle(rate=_rate * k48, per_cycle=[spend(1, k48), form(2, short48)], publish_extent=True)
    split63 = cycle(rate=_rate * k63, per_cycle=[spend(1, k63), form(2, short63)], publish_extent=True)


active = cell.stock(nucleus, "active_atxn3l", U)
extended = cell.stock(nucleus, "k63_tetraubiquitin", U)
parts: tuple[Component, ...] = (
    TetraCleavage(enzyme=active, k48=tetra, k63=extended, short48=di, short63=chain),
    synthesis(active, 0 * U / T, source="Optional nuclear ATXN3L pulse."),
    degradation(active, 0.1 / T, source="Borrow MINDY2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, extended: 0 * U}


# ATXN3L (UniProt Q9H3M9, GO:0004843) supplies the nucleus pool read by TetraCleavage.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ATXN3L", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
