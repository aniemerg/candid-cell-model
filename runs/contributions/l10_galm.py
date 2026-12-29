"""A finite beta-D-galactose pulse feeds the GALK1-accessible pool.

Compare GALT release with and without GALM at matched beta input.
Interpret l05_gba3.galactose as alpha-accessible on the GALK1 side,
retaining the old rapid-access approximation for GBA3 delivery only.
Include both free forms alongside galactose-1-P and transferred sugar.
The optional beta pulse represents newly arrived unmutarotated sugar.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GalactoseRotation(Component):
    source = (
        "Q96C23 RHEA:28675, PMID 12753898 recombinant human GALM. "
        "At 20 C galactose Km 37 mM, not glucose's 54 mM. Borrow as "
        "a combined saturation scale at 1 mM/U like l11_glut5. Handbook "
        "of Food Chemistry, carbohydrates Table 1, 20 C aqueous pyranoses "
        "32% alpha and 63.9% beta. Round beta/alpha to 2, ignoring minor "
        "forms. Assume dilute beta clearance at 1/T per unit enzyme as "
        "for GALK1 and spontaneous relaxation at 5% of that hazard."
    )
    enzyme: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    km = parameter(37 * U, within=(0.001 * U, 1000 * U))
    turnover = parameter(37 / T, nonnegative=True)
    spontaneous = parameter(0.05 / T, nonnegative=True)
    ratio = parameter(2, within=(0.001, 1000))
    _rate = spontaneous + turnover * enzyme / (km + alpha + beta)
    make_alpha = flow(source=beta, target=alpha, rate=_rate * beta, publish_total=True)
    make_beta = flow(source=alpha, target=beta, rate=_rate * ratio * alpha, publish_total=True)


galm = cell.stock(cytosol, "active_galm", U)
beta = cell.stock(cytosol, "beta_d_galactose", U)
reaction = GalactoseRotation(enzyme=galm, alpha=galactose, beta=beta)
parts: tuple[Component, ...] = (
    reaction, Access(pool=galactose).named("alpha_galactose_access"),
    synthesis(galm, 0.05 * U / T, source="Match illustrative GALK1 unit site supply."),
    degradation(galm, 0.05 / T, source="Borrow GALK1 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {galm: 1 * U, beta: 0 * U}
