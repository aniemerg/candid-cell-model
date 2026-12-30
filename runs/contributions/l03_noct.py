"""R-HSA-9859959. Matrix NOCT preserves redox state during hydrolysis.

Human NOCT, PMC13340911 Fig 1C, purified enzyme: NADP+ and NADPH
turnovers 53 and 52 per second, respectively. Borrow equal turnover
and the reported relative efficiencies 78:265. Assume competition at
one site. No mapping of assay concentrations or seconds onto U or T.
ME3 competes for NADP+, AASS for NADPH. Products feed matrix oxidation
and respiratory entry respectively. Each transfer releases one Pi.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixNocturnin(Component):
    source = (
        "Assume NADPH half saturation at 1 U without competitor, "
        "water and divalent cofactor buffered. Choose 0.1/T ceiling "
        "per enzyme to redistribute cofactors more slowly than unit "
        "complex I turnover. Share NADP+ at two pool equivalents per T. "
        "Hold delivery constant over a short interval of the clock."
    )
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    relative = parameter(78 / 265, nonnegative=True)
    turnover = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(oxidized, capacity=limit * oxidized, grant=proportional)
    _rate = turnover * enzyme / (1 * U + reduced + relative * oxidized)
    remove_oxidized = cycle(
        rate=_rate * relative * oxidized,
        per_cycle=[spend(1, oxidized), form(1, nad), form(1, pi)], publish_extent=True,
    )
    remove_reduced = cycle(
        rate=_rate * reduced,
        per_cycle=[spend(1, reduced), form(1, nadh), form(1, pi)], publish_extent=True,
    )


enzyme = cell.stock(matrix, "active_noct", U)
reaction = MatrixNocturnin(enzyme=enzyme, oxidized=nadp, reduced=nadph, nad=nad, nadh=nadh, pi=phosphate)
# Newly supplied NOCT must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_noct
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as noct_location
from runs.nuclear_inventory import cell as noct_inventory
from runs.contributions.l09_turnover import Access as noct_access
noct_unloaded = noct_inventory.stock(noct_location, "noct_unloaded", U)
noct_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    reaction,
    synthesis(noct_unloaded, 0.05 * U / T, source="Assume delivery balances 1 U imported enzyme."),
    degradation(noct_unloaded, noct_retirement, source="Borrow GLUD1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
start[noct_unloaded] = 0 * U
parts = (*parts,
    noct_access(pool=noct_unloaded).named("bl_noct_unloaded_access"),
    noct_access(pool=enzyme).named("bl_noct_competent_access"),
)
