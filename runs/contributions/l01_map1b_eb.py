"""Connect translated MAP1B to the cytosolic EB1 and EB3 reserve.

P46821, PMC3642684 reports EB1/3 sequestration by MAP1B in
developing neuronal cells. Transfer to the human product of l05_cap
with rapid processing and one available EB-dimer site per translated
precursor. Assume sequestration excludes CLIP-170 and kinase access.
No extra tubulin required for these soluble complexes.

Vary MAP1B translation at matched EB supplies and compare CLIP-170
loading and EB3-associated TTBK2. Sum free product and both complexes
against cumulative translation, retaining one respective EB dimer
in each complex outside the growing-end pools.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_cap import product
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mapre1 import eb1
from runs.contributions.l12_mapre3 import eb3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleSequestration(TransContact):
    source = (
        "Assume reversible 1:1 capture at 1/(U T) with 2 T residence, "
        "twice EB3 kinase residence. No paralog preference assigned."
    )


first = cell.stock(cytosol, "map1b_soluble_eb1", U)
third = cell.stock(cytosol, "map1b_soluble_eb3", U)
parts: tuple[Component, ...] = (
    Access(pool=product).named("map1b_eb_access"),
    SolubleSequestration(receptor=product, sites=eb1, occupied=first).named("map1b_eb1"),
    SolubleSequestration(receptor=product, sites=eb3, occupied=third).named("map1b_eb3"),
)
start: dict[Stock, Quantity] = {first: 0 * U, third: 0 * U}
