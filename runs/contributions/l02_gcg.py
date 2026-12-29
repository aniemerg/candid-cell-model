"""Choose pancreatic alpha cells for this optional secretory context.

P01275 104819-20 (TAS, granule lumen). PMC10428003 describes human
alpha cell proglucagon processing through glicentin and PC2. Follow
only the glucagon-bearing region and count the GRPP coproduct. Other
fragments and alternative intestinal products are outside the balance.
Use existing cytosol-indexed secretory stages as in l02_qpct.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GranuleConversion(Component):
    source = (
        "Assume 0.5/T transit and initial cleavage as one delay. Count "
        "active PC2 after maturation. At 1 U glicentin assume half-maximal "
        "processing with a ceiling of 1 U/T per U enzyme. This synthetic "
        "saturation permits precursor accumulation. No stimulated release."
    )
    golgi: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    coproduct: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    package = flow(source=golgi, target=intermediate, rate=transit * golgi)
    process = cycle(rate=turnover * enzyme * intermediate / (half + intermediate),
                    per_cycle=[move(1, intermediate, hormone), form(1, coproduct)], publish_extent=True)


er, loaded, outbound, golgi, glicentin, enzyme, glucagon, grpp = (
    cell.stock(cytosol, "alpha_cell_" + name, U) for name in
    ("progcg_er", "progcg_copii", "progcg_outbound", "progcg_golgi",
     "glicentin", "granule_pcsk2", "granule_glucagon", "granule_grpp")
)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("progcg_export")
route = GranuleConversion(golgi=golgi, intermediate=glicentin, enzyme=enzyme,
                          hormone=glucagon, coproduct=grpp)
supply = synthesis(enzyme, 0.05 * U / T, source="Assume delivery balances loss at 0.5 U PC2.")
loss = degradation(enzyme, 0.1 / T, source="Synthetic mean lifetime of 10 T.")
parts: tuple[Component, ...] = (export, route, supply, loss)
start: dict[Stock, Quantity] = {
    er: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U,
    glicentin: 0 * U, enzyme: 0.5 * U, glucagon: 0 * U, grpp: 0 * U,
}
