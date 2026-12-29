"""Q14CZ7 PMID 27789713. Human cells lacking FASTKD3 showed
longer mature MT-CO2 and MT-ND2 RNA half-lives. Test increased
access to matrix RNA turnover, without assigning direct cleavage
or binding to FASTKD3. CO1 translation is a separate observation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_matrix_decay import enzyme, phosphate, adp_m
from runs.contributions.l03_trmt61b import co2, co2_marked
from runs.contributions.l03_mtnd2 import message as nd2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TemplateLoss(Component):
    source = (
        "Assume basal exposure half of l03_matrix_decay, restored "
        "to its reference at unit FASTKD3. Equal response for both "
        "CO2 methylation states. As in that model, retire the RNA "
        "body after one terminal adenylate phosphorolysis."
    )
    regulator: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(0.1 / (U * T), nonnegative=True)
    _exposure = 0.5 + regulator / (1 * U + regulator)
    digest = cycle(rate=k * nuclease * template * _exposure * pi / (1 * U + pi),
                   per_cycle=[move(1, template, retired), move(1, pi, adp)], publish_extent=True)


factor = cell.stock(matrix, "matrix_fastkd3", U)
parts: tuple[Component, ...] = (
    Access(pool=co2).named("co2_template_access"),
    synthesis(factor, 0.05 * U / T, source="Balance unit matrix FASTKD3."),
    degradation(factor, 0.05 / T, source="Borrow generic 20 T matrix RNA factor lifetime."),
)
start: dict[Stock, Quantity] = {factor: 1 * U}
for name, template in (("co2", co2), ("co2_m1a", co2_marked), ("nd2", nd2)):
    retired = cell.stock(matrix, "retired_template_" + name, U)
    parts += (TemplateLoss(regulator=factor, nuclease=enzyme, template=template, retired=retired,
                           pi=phosphate, adp=adp_m).named("fastkd3_" + name),)
    start[retired] = 0 * U
# Compare COX20 capture and ND4L incorporation at fixed message
# inputs and lower factor. Count retired CO2 bodies with both
# template states. Each loss adds one ADP regardless of body length.
