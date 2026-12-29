"""P35527. doi:10.1038/s41556-026-02087-4 discusses K1 as the
presumptive K9 partner in palmoplantar epidermis. Use that choice
only in a suprabasal palm or sole cohort. Assume overlap with
K10 and independent packing of each dimer species.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krt10 import EpidermalAssembly, k1, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PalmoplantarAssembly(EpidermalAssembly):
    source = (
        "Borrow K1/K10 association 1/(U T) and packing 0.5/(U T). "
        "One K1 per K9 and one accessible plakin contact per pair "
        "of dimers. No isoform preference assumed."
    )


k9, pair, packed = (cell.stock(cytosol, label, U) for label in (
    "krt9_free", "k1_k9_dimer", "filament_k1_k9_tetramers",
))
parts: tuple[Component, ...] = (
    PalmoplantarAssembly(type_one=k9, type_two=k1, pair=pair, packed=packed, sites=accessible),
    Access(pool=k1).named("krt1_partner_access"),
    Access(pool=k9).named("krt9_access"),
    synthesis(k9, 0 * U / T, source="Optional palmoplantar K9 supply."),
    degradation(k9, 0.05 / T, source="Borrow 20 T unpaired lifetime from K2."),
)
# Compare K10 incorporation at fixed K1 across K9 inputs. Include
# one K1 per dimer and two per tetramer across both routes.
start: dict[Stock, Quantity] = {k9: 0 * U, pair: 0 * U, packed: 0 * U}
