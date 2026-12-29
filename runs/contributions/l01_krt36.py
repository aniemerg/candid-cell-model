"""CPX-5663. Hair cortex K36 partitions between K86 and K81.

PMIDs 26181054, 32296183 for the curated 1:1 K36/K86 pair.
Cell Struct Funct 39, article 13021, recombinant human hair keratin
assembly supports K36/K81 as an alternative. Select overlapping
expression during cortical differentiation. Exclude later hardening.

At matched K36 and K86 vary K81. Compare K36/K86 incorporation
and free keratin contacts available for periplakin. Each pair contains
one of each chain, each packed unit two. Sum K36 over both paths.
Assume a single accessible contact per packed unit before hardening,
without treating attached plaque occupancy as additional filament.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krt10 import EpidermalAssembly, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CortexPacking(EpidermalAssembly):
    source = (
        "Transfer epidermal 1/(U T) pairing and 0.5/(U T) packing "
        "to both routes. Assume stable assemblies and no mixed tetramers."
    )


k36, k86, k81, pair86, pair81, packed86, packed81 = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "krt36_free", "krt86_free", "krt81_free", "k36_k86_dimer", "k36_k81_dimer",
        "k36_k86_tetramers", "k36_k81_tetramers",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=k36).named("hair_k36_partner_access"),
    CortexPacking(type_one=k36, type_two=k86, pair=pair86, packed=packed86,
                  sites=accessible).named("hair_k36_k86"),
    CortexPacking(type_one=k36, type_two=k81, pair=pair81, packed=packed81,
                  sites=accessible).named("hair_k36_k81"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
