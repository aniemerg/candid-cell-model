"""P07437. PMID 12716939 supports Parkin interaction and ubiquitination
of beta-tubulin in cell and tissue studies. Select a folding-delayed TUBB
cohort as a hypothesis. Restrict to accessible chains before CCT capture,
excluding folded heterodimers and polymer. Follow the first ubiquitin only.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_pink1_ub import parkin
from runs.contributions.l09_rnf144a import EndosomalRbr
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2l3 import charged, idle
from runs.contributions.l12_tubulin_cct import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChainTagging(EndosomalRbr):
    source = (
        "As in l09_prkn_aggregate assume a competent soluble Parkin "
        "pulse. Borrow substrate-first RBR kinetics with UBE2L3, "
        "1/(U T) recruitment, 2 T escape and 0.5 T relay steps. "
        "Treat tagged chains as unavailable for folding during the "
        "pulse without assigning a degradation signal."
    )


pair, ternary, intermediate, tagged = (
    cell.stock(cytosol, name, U) for name in (
        "parkin_tubb", "parkin_tubb_ube2l3_ub", "parkin_ub_tubb", "mono_ub_tubb",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=beta.chain).named("unfolded_tubb_access"),
    Access(pool=pair).named("parkin_tubb_access"),
    ChainTagging(enzyme=parkin, client=beta.chain, pair=pair, charged=charged,
                 ternary=ternary, intermediate=intermediate, idle=idle, tagged=tagged),
)
# At fixed alpha and beta inputs compare TBCA loading and CCT demand.
# Each stage holds one beta chain, all except tagged retain Parkin.
# Ternary through tagged also retain one ubiquitin.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, ternary, intermediate, tagged)}
