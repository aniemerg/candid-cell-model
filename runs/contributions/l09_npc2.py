"""P61916, PMID 18772377. Purified NPC2 supports bidirectional
cholesterol exchange between bilayers and NPC1. Model net forward
passage during lysosomal ester delivery to the limiting membrane pool.
No direct NPC2 transport through the membrane and no ATP debit.

Resolve l11_msr1.carrier as the membrane NPC1 capacity of the original
pair, keeping its existing supply and loss. Supply only luminal NPC2.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l11_msr1 import salvage, carrier, sterol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolHandoff(Component):
    source = (
        "Approximate rapid binding at each stage by A*B/(K+A+B), "
        "bounded by both available totals. Treat l11_msr1 sterol as "
        "total exchangeable lumenal cholesterol including transiently "
        "bound molecules. Assume K=1 U for each stage and 2/T turnover "
        "to recover the 0.5/T dilute export hazard at unit carriers."
    )
    npc2: Stock = reads_amount(U)
    npc1: Stock = reads_amount(U)
    cholesterol: Stock = reads_amount(U)
    export: Flow = reads_flow(U / T)
    affinity = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    _loaded = npc2 * cholesterol / (affinity + npc2 + cholesterol)
    _paired = npc1 * _loaded / (affinity + npc1 + _loaded)
    handoff = control(target=export, replace=turnover * _paired)


npc2 = cell.stock(lysosome, "competent_luminal_npc2", U)
parts: tuple[Component, ...] = (
    SterolHandoff(npc2=npc2, npc1=carrier, cholesterol=sterol, export=salvage.export),
    synthesis(npc2, 0.1 * U / T, source="Match NPC1 effective mature delivery."),
    degradation(npc2, 0.1 / T, source="Assume NPC1-like 10 T lifetime."),
)
start: dict[Stock, Quantity] = {npc2: 1 * U}
