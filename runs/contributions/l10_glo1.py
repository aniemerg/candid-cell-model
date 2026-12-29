"""Reversible glutathionylation of the shared GLO1 cohort.

At matched methylglyoxal compare HAGH recovery as GSR varies. Include
one glutathione unit per modified GLO1 alongside free GSH, twice GSSG,
hemithioacetal and ester. Only free enzyme enters the existing turnover
and rearrangement routes. No additional catalytic supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_hagh import glo1
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlyoxalaseRedox(Component):
    source = (
        "Q04760 PMID 20454679 native human erythrocyte GLO1 mixed "
        "disulfide at Cys139 and inhibition. Native and reduced apparent "
        "methylglyoxal/GSH Km 1.3 and 0.7 mM do not resolve activity of "
        "pure marked enzyme. Take full inhibition as a limiting case. "
        "Model one thiol exchange per enzyme equivalent with effective "
        "0.5/(U T) rates both ways, half the upstream unit encounter "
        "scale. No inference of equilibrium from those substrate Km values."
    )
    enzyme: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    oxidation = parameter(0.5 / (U * T), nonnegative=True)
    reduction = parameter(0.5 / (U * T), nonnegative=True)
    inhibit = cycle(rate=oxidation * enzyme * disulfide,
                    per_cycle=[move(1, enzyme, modified), move(1, disulfide, thiol)],
                    publish_extent=True)
    restore = cycle(rate=reduction * modified * thiol,
                    per_cycle=[move(1, modified, enzyme), move(1, thiol, disulfide)],
                    publish_extent=True)


modified = cell.stock(cytosol, "glo1_mixed_disulfide", U)
reaction = GlyoxalaseRedox(enzyme=glo1, modified=modified, thiol=gsh, disulfide=gssg)
parts: tuple[Component, ...] = (
    reaction, Access(pool=glo1).named("free_glo1_access"),
    Access(pool=gssg).named("cytosolic_gssg_access"),
)
start: dict[Stock, Quantity] = {modified: 0 * U}
