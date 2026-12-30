"""A finite beta-D-galactose pulse feeds the GALK1-accessible pool.

Compare GALT release with and without GALM at matched beta input.
Interpret l05_gba3.galactose as alpha-accessible on the GALK1 side,
retaining the old rapid-access approximation for GBA3 delivery only.
Include both free forms alongside galactose-1-P and transferred sugar.
The optional beta pulse represents newly arrived unmutarotated sugar.

MAR07745, RHEA:10267. Resolve a separate glucose pulse until mixing
with GLUT4 glucose, which already represents both anomers. Both forms
can enter that pool. Assume equal 1 T mixing and retain bulk glucose
competition for GALM even after mixing. Count pulse alpha + beta + bulk
before HK1 capture. Use 64:36 aqueous beta:alpha (U Calgary Chemistry
351, Ch25 Mutarotation). Ignore the open-chain population.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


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
    fresh_a: Stock = reads_amount(U)
    fresh_b: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    km = parameter(37 * U, within=(0.001, 1000))
    turnover = parameter(37 / T, nonnegative=True)
    spontaneous = parameter(0.05 / T, nonnegative=True)
    ratio = parameter(2, within=(0.001, 1000))
    glucose_km = parameter(54 * U, within=(0.001, 1000))
    mixing = parameter(1 / T, nonnegative=True)
    _free = enzyme / (1 + (alpha + beta) / km + (fresh_a + fresh_b + bulk) / glucose_km)
    _rate = spontaneous + turnover * _free / km
    _glucose_rate = spontaneous + turnover * _free / glucose_km
    glucose_alpha = flow(source=fresh_b, target=fresh_a, rate=_glucose_rate * fresh_b)
    glucose_beta = flow(source=fresh_a, target=fresh_b, rate=_glucose_rate * (64 / 36) * fresh_a)
    mix_alpha = flow(source=fresh_a, target=bulk, rate=mixing * fresh_a, publish_total=True)
    mix_beta = flow(source=fresh_b, target=bulk, rate=mixing * fresh_b, publish_total=True)
    make_alpha = flow(source=beta, target=alpha, rate=_rate * beta, publish_total=True)
    make_beta = flow(source=alpha, target=beta, rate=_rate * ratio * alpha, publish_total=True)


galm = cell.stock(cytosol, "active_galm", U)
beta = cell.stock(cytosol, "beta_d_galactose", U)
fresh_a = cell.stock(cytosol, "fresh_alpha_glucose", U)
fresh_b = cell.stock(cytosol, "fresh_beta_glucose", U)
reaction = GalactoseRotation(enzyme=galm, alpha=galactose, beta=beta,
                             fresh_a=fresh_a, fresh_b=fresh_b, bulk=glucose)
# GALM (UniProt Q96C23, RHEA:28675) supplies the cytosol pool read by GalactoseRotation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "GALM", galm, 0.05 * U / T,
    source='Match illustrative GALK1 unit site supply.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    # Three unit demands on the alpha-accessible pool: GALK1 (l03_galt),
    # the mutarotation above and AKR1B1 reduction (l05_akr1b1_galactose).
    # The default ceiling covers two.
    Access(pool=galactose, ceiling=3 / T).named("alpha_galactose_access"),
    Access(pool=fresh_a).named("fresh_glucose_a_access"),
    Access(pool=fresh_b).named("fresh_glucose_b_access"),
    *expression_birth.parts,
    degradation(galm, 0.05 / T, source="Borrow GALK1 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {galm: 1 * U, beta: 0 * U, fresh_a: 0 * U, fresh_b: 0 * U}
start.update(expression_birth.start)
