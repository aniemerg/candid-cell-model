"""CPX-5665, PMIDs 26181054 and 32296183. Select the 1:1
K25/K71 pair in an optional hair follicle inner root sheath
cohort (Q7Z3Z0 and Q3SY84). Other pairings such as K25/K5
(PMID 28899683) are outside this pulse. No exclusivity inferred.

Compare free junctional contacts and plakin recruitment across
K71 inputs at matched K25. Count one of each chain per dimer
and two per packed tetramer. Contacts measure capacity only.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_krt10 import EpidermalAssembly, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SheathAssembly(EpidermalAssembly):
    source = (
        "Borrow K1/K10 pairing 1/(U T) and packing 0.5/(U T). "
        "Assume one exposed contact per incorporated tetramer "
        "during a short filament assembly pulse before turnover."
    )


k25, k71, pair, packed = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("krt25_free", "krt71_free", "k25_k71_dimer", "filament_k25_k71_tetramers")
)
parts: tuple[Component, ...] = (
    SheathAssembly(type_one=k25, type_two=k71, pair=pair, packed=packed, sites=accessible),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
