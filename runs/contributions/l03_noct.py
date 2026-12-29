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
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0.05 * U / T, source="Assume delivery balances 1 U imported enzyme."),
    degradation(enzyme, 0.05 / T, source="Borrow GLUD1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
