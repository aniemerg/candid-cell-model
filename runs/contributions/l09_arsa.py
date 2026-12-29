"""P15289 RHEA:21300. PMID 24294900 used unmodified sulfatide and
Azure A detection of residual substrate. UniProt reports Km 0.099 mM
(99 micromolar) for that assay. U counts lipid equivalents with no
specified lysosomal volume or presentation fraction. Use an assumed
half-saturation in U instead of treating assay concentration as amount.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ids import sulfate
from runs.contributions.l10_sulfatide import surface
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfatideTurnover(Component):
    source = (
        "In the Schwann-like l10_sulfatide scenario, assume only free "
        "lipid enters the degradative route at the 0.1/T laminin "
        "dissociation scale. Resolve one accessible lysosomal cohort. "
        "Assume nonlimiting saposin B presentation, buffered water "
        "and protons, 1 U half-response and 1/T maximal turnover."
    )
    exposed: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    delivery = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    internalize = flow(source=exposed, target=substrate, rate=delivery * exposed)
    hydrolyze = cycle(rate=turnover * active * substrate / (half + substrate),
                      per_cycle=[spend(1, substrate), form(1, product), form(1, sulfate)])


active = cell.stock(lysosome, "mature_arsa", U)
substrate = cell.stock(lysosome, "sulfatide", U)
product = cell.stock(lysosome, "galactosylceramide", U)
parts: tuple[Component, ...] = (
    SulfatideTurnover(exposed=surface, substrate=substrate, active=active,
                      product=product, sulfate=sulfate),
    synthesis(active, 0.05 * U / T, source="Assume effective delivery of mature enzyme."),
    degradation(active, 0.05 / T, source="Assume lifetime twice the surface transit time of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, product: 0 * U}
