"""MAR06396 net reduction, resolved at glutathione. Human neutrophil
glutaredoxin PMC1217296 apparent Km 250 micromolar DHA and 2 mM
GSH. Assume 1 mM/U locally, separable saturation and GSTO2 model
2/T turnover. No conversion from protein-specific activity or total
hepatocyte copies. Count 1 U competent cytosolic GLRX sites.
Use GSTO2 donor allocation. Each recovered vitamin consumes two
GSH equivalents. GSR restores them at one NADPH cost with no
second NADPH debit here. Compare SVCT1 pool and GSSG under
limiting GSR. Retain enzyme, buffer protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l02_clic1 import dha, inside, gsh, gssg


class GlutaredoxinRecovery(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    dha: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    gssg: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    vitamin_half = parameter(0.25 * U, within=(0.001, 1000))
    thiol_half = parameter(2 * U, within=(0.001, 1000))
    reduce = cycle(
        rate=turnover * active * dha / (vitamin_half + dha) * gsh / (thiol_half + gsh),
        per_cycle=[spend(1, dha), spend(2, gsh), form(1, inside), form(1, gssg)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "cytosolic_glrx_sites", U)
reaction = GlutaredoxinRecovery(
    active=active,
    dha=dha,
    gsh=gsh,
    inside=inside,
    gssg=gssg,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
}
