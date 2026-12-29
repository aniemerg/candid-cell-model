"""Differentiating keratinocyte pulse. R03 P13645 GO:0046982,
GO:0051290 and GO:0030216. PMC6545558 Fig 1, human K1/K10 1B
heterotetramer crystal structure. Follow one K1 per K10 and two pairs
per tetramer. Omit alternative K2 and lump subsequent packing into
one incorporation step without assigning a filament length.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpidermalAssembly(Component):
    source = (
        "Assume stable incorporation over 4 T, 1 T initial pairing and "
        "1 T fractional dimer depletion at unit supply. One effective "
        "contact per incorporated tetramer is a capacity estimate. Site "
        "occupancy by periplakin or DSC2 does not remove filament mass."
    )
    type_one: Stock = reads_amount(U)
    type_two: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    packed: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    packing = parameter(0.5 / (U * T), nonnegative=True)
    dimerize = cycle(rate=association * type_one * type_two,
                     per_cycle=[spend(1, type_one), spend(1, type_two), form(1, pair)])
    incorporate = cycle(rate=packing * pair * pair,
                        per_cycle=[spend(2, pair), form(1, packed), form(1, sites)])


k1 = cell.stock(cytosol, "krt1_free", U)
k10 = cell.stock(cytosol, "krt10_free", U)
dimer = cell.stock(cytosol, "k1_k10_dimer", U)
packed = cell.stock(cytosol, "filament_k1_k10_tetramers", U)
assembly = EpidermalAssembly(type_one=k10, type_two=k1, pair=dimer, packed=packed, sites=accessible)
parts: tuple[Component, ...] = (assembly,)
# Supply K1 alongside this K10 pulse. Each chain total is free + dimer + 2 packed.
start: dict[Stock, Quantity] = {k1: 0 * U, k10: 2 * U, dimer: 0 * U, packed: 0 * U}
