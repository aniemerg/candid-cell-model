"""PMID 20346438, wild-type K74 incorporation in K5/K14-positive
human MCF-10A epithelial cells. Conditional coexpression only.
No inference of an obligatory K14 partner in the native inner root
sheath. Compare K5 incorporation and plakin access at fixed TP63
output. Count one K14 per either dimer and two per packed tetramer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_tp63 import k14
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krt10 import EpidermalAssembly, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class K74Incorporation(EpidermalAssembly):
    source = (
        "Approximate network incorporation by one type II K74 paired "
        "with one type I K14, prior to tetramerization. Borrow K25/K71 "
        "1/(U T) pairing and 0.5/(U T) packing and one functional contact "
        "per tetramer. No affinity estimate from colocalization."
    )


k74, pair, packed = (
    cell.stock(cytosol, name, U) for name in
    ("krt74_free", "k74_k14_dimer", "filament_k74_k14_tetramers")
)
parts: tuple[Component, ...] = (
    Access(pool=k14).named("epithelial_krt14_access"),
    K74Incorporation(type_one=k14, type_two=k74, pair=pair, packed=packed, sites=accessible),
)
start: dict[Stock, Quantity] = {k74: 0 * U, pair: 0 * U, packed: 0 * U}
