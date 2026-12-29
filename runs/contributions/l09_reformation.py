"""Lysosomal service capacity seen from the cytosol, in fusion equivalents.

CPX-20045 Description and GO:0005764. Chang et al., JCI 2014, PMID 25365221,
human cultured cells: impaired spastizin or spatacsin depletes free lysosomes
and leaves accumulated autolysosomes. Place the dependence on initiation
of tubules, with separate subsequent maturation. One slot per ferritin load
is a synthetic capacity normalization, not an organelle count.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Reformation(Component):
    source = (
        "CPX-20045 physical interaction evidence. Use active assembled AP5–"
        "spastizin–spatacsin as a proxy for remodeling competence. Assume "
        "a mean 1 T in each stage at 1 U machinery to resolve the lag "
        "over the 4 T scenario. No measured timescale is inferred."
    )
    machinery: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tubules: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    initiation = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    extend = flow(source=spent, target=tubules, rate=initiation * machinery * spent)
    return_slots = flow(source=tubules, target=ready, rate=maturation * tubules, publish_total=True)


machinery = cell.stock(cytosol, "ap5_spastizin_spatacsin", U)
ready = cell.stock(cytosol, "fusion_ready_lysosome_capacity", U)
spent = cell.stock(cytosol, "spent_autolysosome_capacity", U)
tubules = cell.stock(cytosol, "reforming_lysosome_capacity", U)
reform = Reformation(machinery=machinery, spent=spent, tubules=tubules, ready=ready)
# Assume assembly and loss balance at 1 U, with a lifetime longer than the pulse.
supply = synthesis(machinery, 0.1 * U / T, source="Assumed assembly at 0.1 U/T.")
loss = degradation(machinery, 0.1 / T, source="Assumed 10 T mean complex lifetime.")
parts: tuple[Component, ...] = (reform, supply, loss)
start: dict[Stock, Quantity] = {
    machinery: 1 * U, ready: 1 * U, spent: 0 * U, tubules: 0 * U,
}
