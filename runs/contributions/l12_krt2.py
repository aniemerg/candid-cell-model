"""P35908, human suprabasal K2. PMID 24751727 supports K2/K10
interdependence in mouse epidermis. Compare K2-rich and K1-rich
pulses at fixed K10. Treat overlap as an optional transition state,
not uniform coexpression. Read K1 incorporation and availability of
filament contacts for periplakin. Each pair holds one of each chain,
each tetramer two. Sum K10 across both branches. Contact occupancy
does not consume further keratin mass.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krt10 import EpidermalAssembly, k10, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class K2Packing(EpidermalAssembly):
    source = (
        "Transfer K1/K10 architecture and rates from l12_krt10. "
        "Use 1/(U T) pairing and 0.5/(U T) packing with a single "
        "plakin contact per tetramer. Ignore mixed K1/K2 tetramers."
    )


k2, pair, packed = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("krt2_free", "k2_k10_dimer", "filament_k2_k10_tetramers")
)
parts: tuple[Component, ...] = (
    K2Packing(type_one=k10, type_two=k2, pair=pair, packed=packed, sites=accessible),
    Access(pool=k10).named("krt10_partner_access"),
    Access(pool=k2).named("krt2_access"),
    synthesis(k2, 0 * U / T, source="Optional suprabasal K2 supply."),
    degradation(k2, 0.05 / T, source="Assume 20 T unpaired lifetime and stable assemblies."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
