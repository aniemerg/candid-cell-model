"""Q92947 RHEA:13389, PMID 8541831. Active FAD-loaded mitochondrial
GCDH sites. For glutaryl-CoA use the pH 7.5 apparent Km of 5.5
micromolar from Q92947 (PMIDs 17176108 and 6423663), distinct
from 4.7 at pH 6.5. No assumption of varying cellular pH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_dhtkd1 import glutaryl
from runs.contributions.l03_acaa2 import crotonyl
from runs.contributions.l10_etf import oxidized, radical
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutarylOxidation(Component):
    source = (
        "Use IVD's 1 micromolar/U acyl and ETF scale. Borrow its "
        "2 U ETF midpoint and maximum 1.6/T as illustrative. Represent "
        "the two-electron reduction by two sequential one-electron ETF "
        "transfers into the shared semiquinone pool. Buffer protons."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    half = parameter(5.5 * U, nonnegative=True)
    turnover = parameter(1.6 / T, nonnegative=True)
    convert = cycle(
        rate=turnover * active * substrate / (half + substrate) * oxidant / (2 * U + oxidant),
        per_cycle=[move(1, substrate, product), form(1, gas), move(2, oxidant, reduced)],
        publish_extent=True,
    )


active = cell.stock(matrix, "fad_loaded_gcdh", U)
route = GlutarylOxidation(active=active, substrate=glutaryl, product=crotonyl,
                           gas=co2, oxidant=oxidized, reduced=radical)
# PMID 29449567 Data 2 row 1753. Use mean of human nondividing
# hepatocyte half-lives 265.518 and 332.267 h for active enzyme by
# analogy. Local time convention 10 min/T.
loss = 0.693147 / (298.8925 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balance unit FAD-loaded site supply."),
    degradation(active, loss, source="Hepatocyte protein turnover proxy above."),
)
# At fixed oxoadipate vary oxidized ETF supply and follow ECHS1
# hydration. Each C5 chain becomes one C4 chain plus one CO2.
start: dict[Stock, Quantity] = {active: 1 * U}
