"""Q92947 RHEA:13389, PMID 8541831. Active FAD-loaded mitochondrial
GCDH sites. For glutaryl-CoA use the pH 7.5 apparent Km of 5.5
micromolar from Q92947 (PMIDs 17176108 and 6423663), distinct
from 4.7 at pH 6.5. No assumption of varying cellular pH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_dhtkd1 import glutaryl
from runs.contributions.l03_acaa2 import crotonyl
from runs.contributions.l10_etf import oxidized, radical
from runs.contributions.l10_idh3 import co2
from runs.contributions.l06_auh import auh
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
    competitor: Stock = reads_amount(U)
    # doi:10.1021/bi015637p human GCDH, competitive Ki 1 micromolar.
    # Keep the normal channelled intermediate internal. Follow an
    # optional free E-glutaconyl-CoA input without assuming leakage.
    half = parameter(5.5 * U, nonnegative=True)
    turnover = parameter(1.6 / T, nonnegative=True)
    convert = cycle(
        rate=turnover * active * substrate / (half * (1 + competitor / (1 * U)) + substrate) * oxidant / (2 * U + oxidant),
        per_cycle=[move(1, substrate, product), form(1, gas), move(2, oxidant, reduced)],
        publish_extent=True,
    )


class GlutaconylHydration(Component):
    source = (
        "MAR11514, RHEA:68458. PMID 16640564 recombinant human AUH "
        "kcat in /s and Km in micromolar for E-glutaconyl (1.4, 2.4) "
        "and E-3-methylglutaconyl (5.1, 8.3). Scale the l06_auh "
        "dilute coefficient by the specificity ratio. Buffer water. "
        "Isolate the AUH contribution, omitting intrinsic GCDH hydration."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    hydrated: Stock = reads_amount(U)
    k = parameter(((1.4 / 2.4) / (5.1 / 8.3)) / (U * T), nonnegative=True)
    hydrate = flow(source=free, target=hydrated, rate=k * enzyme * free, publish_total=True)


free = cell.stock(matrix, "e_glutaconyl_coa", U)
hydrated = cell.stock(matrix, "3_hydroxyglutaryl_coa", U)
active = cell.stock(matrix, "fad_loaded_gcdh", U)
route = GlutarylOxidation(active=active, substrate=glutaryl, product=crotonyl,
                           competitor=free, gas=co2, oxidant=oxidized, reduced=radical)
# PMID 29449567 Data 2 row 1753. Use mean of human nondividing
# hepatocyte half-lives 265.518 and 332.267 h for active enzyme by
# analogy. Local time convention 10 min/T.
loss = 0.693147 / (298.8925 * 6 * T)
parts: tuple[Component, ...] = (
    route, GlutaconylHydration(enzyme=auh, free=free, hydrated=hydrated),
    synthesis(active, loss * (1 * U), source="Balance unit FAD-loaded site supply."),
    degradation(active, loss, source="Hepatocyte protein turnover proxy above."),
)
# At fixed oxoadipate vary oxidized ETF supply and follow ECHS1
# hydration. Each C5 chain becomes one C4 chain plus one CO2.
# With a dilute free pulse compare AUH activity. Hydration preserves
# the C5 ester and relieves competition for crotonyl formation.
start: dict[Stock, Quantity] = {active: 1 * U, free: 0 * U, hydrated: 0 * U}
