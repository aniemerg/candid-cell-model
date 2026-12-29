"""Q92791. Finite SC65 (P3H4) limits the P3H3:SC65 scaffold that holds LH1.

PMID 27119146 (PMC4847768, mouse Sc65-null skin, bone and fibroblasts)
reports an ER complex of SC65 with P3H3, lysyl hydroxylase 1 and
cyclophilin B; without SC65 the complex is unstable, P3H3 protein is
lost, LH1 falls and helical cross-linking lysines of type I collagen
are under-hydroxylated. PMID 28115524 finds the same lysine defect in
P3h3-null and Sc65-null mouse tissues and no change at known
3-hydroxyproline sites. PMID 23959653 places SC65 in the ER.

Pair free SC65 with free P3H3 to make the scaffold that l02_p3h3 lets
existing active LH1 occupy. An unpaired subunit is lost faster than a
paired one, so either supply limits the scaffold, the LH1 it protects
and the assisted share of helical hydroxylysine on procollagen I.
Direction is measured in mouse. Rates and the symmetric instability
of unpaired SC65 are assumed. Cyclophilin B is not counted here.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l02_p3h3 import scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LeprecanPairing(Component):
    source = (
        "PMID 27119146 co-purification of SC65 and P3H3 from mouse cells. "
        "Assume one SC65 per P3H3, 1/(U T) association and a 20 T mean "
        "paired lifetime. No affinity was measured. The LH1-occupied "
        "scaffold does not separate until l02_p3h3 releases LH1."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(0.05 / T, nonnegative=True)
    join = cycle(
        rate=association * first * second,
        per_cycle=[spend(1, first), spend(1, second), form(1, pair)],
        publish_extent=True,
    )
    part = cycle(
        rate=separation * pair,
        per_cycle=[spend(1, pair), form(1, first), form(1, second)],
        publish_extent=True,
    )


sc65 = cell.stock(cytosol, "er_free_p3h4", U)
p3h3 = cell.stock(cytosol, "er_free_p3h3", U)
# Supplies stay at zero so the transferred mouse direction is opt-in,
# as l02_p3h3 left its scaffold. Raise both to engage the scaffold, then
# vary SC65 alone at fixed P3H3 and LH1 supply and compare er_p3h3_sc65,
# er_p3h3_sc65_lh1, er_active_plod1 and procollagen_i_helical_hyl.
# Hepatocyte or fibroblast copies and half-lives for either subunit were
# not found. They are unknown, not zero.
parts: tuple[Component, ...] = (
    Access(pool=sc65).named("l02_p3h4_free_access"),
    Access(pool=p3h3).named("l02_p3h4_free_p3h3_access"),
    LeprecanPairing(first=sc65, second=p3h3, pair=scaffold).named("l02_p3h4_p3h3_pairing"),
    synthesis(sc65, 0 * U / T, source="Optional ER SC65 supply. Assumed."),
    synthesis(p3h3, 0 * U / T, source="Optional ER P3H3 supply. Assumed."),
    degradation(sc65, 0.5 / T, source="Assume a 2 T unpaired lifetime, ten times shorter than paired."),
    degradation(p3h3, 0.5 / T, source="PMID 27119146 P3H3 is lost without SC65. Assume a 2 T unpaired lifetime."),
)
start: dict[Stock, Quantity] = {sc65: 0 * U, p3h3: 0 * U}
