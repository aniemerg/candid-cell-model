"""MAR04174 reaction. Choose human GADL1 Q6ZQY3 on direct aspartate
kinetics. Leave the GAD2 glutamate reaction unchanged. In GADL1-positive
cells, ASPG-derived C4 aspartate can lose CO2 and supply C3 beta-alanine
to CARNS1 alongside UPB1. Each active site holds one PNPO-derived PLP.
Buffer protons. Omit other acidic amino acid substrates.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l01_aspg import asp
from runs.contributions.l02_pnpo import plp
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AspartateDecarboxylation(Component):
    source = (
        "UniProt Q6ZQY3 human enzyme Km 2.72 mM L-aspartate. Assume "
        "1 mM/U, 1/T turnover, 1/(U T) loading and 2 T protected "
        "PLP residence as in l11_gad2."
    )
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    load = cycle(rate=association * empty * cofactor,
                 per_cycle=[move(1, empty, loaded), spend(1, cofactor)])
    unload = cycle(rate=release * loaded, per_cycle=[move(1, loaded, empty), form(1, cofactor)])
    split = cycle(rate=turnover * loaded * substrate / (2.72 * U + substrate),
                  per_cycle=[move(1, substrate, product), form(1, carbon)], publish_extent=True)


apo = cell.stock(cytosol, "apo_gadl1", U)
holo = cell.stock(cytosol, "plp_gadl1", U)
reaction = AspartateDecarboxylation(empty=apo, loaded=holo, cofactor=plp,
                                     substrate=asp, product=beta, carbon=gas)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=apo).named('gadl1_apo_access'),
    synthesis(apo, 0 * U / T, source="Optional GADL1-expressing cohort."),
    degradation(apo, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {apo: 0 * U, holo: 0 * U}
