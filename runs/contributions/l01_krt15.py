"""R-HSA-6806610. Alternative basal K5 partner in stratified epithelium.

PMID 7539810 supports K15 contribution to K5 filaments in mouse
stratified epithelia. Transfer pairing conditionally to the human
basal keratinocyte pulse. Compare TP63-driven K14 incorporation and
periplakin capture after matched K5 supply with or without K15.
Do not extrapolate mechanical compensation.

Count each dimer once and each incorporated tetramer twice in both
chain totals. Sum K5 over K14 and K15 branches. One contact per
tetramer is a shared site budget independent of keratin mass.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_tp63 import k5
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krt10 import EpidermalAssembly, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalAlternative(EpidermalAssembly):
    source = (
        "Borrow K5/K14 pairing 1/(U T) and packing 0.5/(U T). "
        "Assume no mixed tetramers and stable incorporation."
    )


k15, pair, packed = states = tuple(cell.stock(cytosol, label, U) for label in (
    "krt15_free", "k5_k15_dimer", "k5_k15_tetramers",
))
parts: tuple[Component, ...] = (
    BasalAlternative(type_one=k15, type_two=k5, pair=pair, packed=packed, sites=accessible),
    Access(pool=k5).named("basal_k5_choice"),
    Access(pool=k15).named("basal_k15_access"),
    synthesis(k15, 0 * U / T, source="Conditional basal K15 input."),
    degradation(k15, 0.05 / T, source="Borrow 20 T unpaired lifetime from K2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
