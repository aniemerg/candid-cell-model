"""MAR04481 RHEA:24409. Compare AMP formation and PNP substrate
after CD73 release with ENT1 exchange held available. One purine
riboside remains per turnover and one nitrogen joins cytosolic
ammonium. Keep extracellular ADA2 and its ammonium separate.
Buffer protons and water.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l08_ent1 import cyt
from runs.contributions.l09_ada2 import inside
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntracellularAdenosineDeamination(Component):
    source = (
        "Human holo ADA1 PMC8725166. Borrow P00813 adenosine Km "
        "37 µM at pH 5.5, 25 C as a provisional scale only. Assume "
        "1 mM/U as for ENT1, 1/T turnover of zinc-loaded sites "
        "and negligible deoxyadenosine competition."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    km = parameter(0.037 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    deaminate = cycle(rate=turnover * enzyme * substrate / (km + substrate),
                      per_cycle=[move(1, substrate, product), form(1, nitrogen)], publish_extent=True)


active = cell.stock(cytosol, "active_ada1", U)
reaction = IntracellularAdenosineDeamination(enzyme=active, substrate=cyt, product=inside,
                                            nitrogen=ammonium)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
