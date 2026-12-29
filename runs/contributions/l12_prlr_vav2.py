"""Compare Rac1-GTP and WAVE recruitment as PRLR moves to pits.
The receptor stays in l12_prl. Count GTP on Rac1 until shared reset
and one GDP released per exchange. No effect on STAT5 assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_prl import ready
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.contributions.l12_trio_lar import TrioExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProlactinExchange(TrioExchange):
    source = (
        "PMID 15618286: ligand-dependent receptor association in T47D "
        "and Rac1 activation requiring VAV2 and NEK3 in CHO. Conditional "
        "mammary epithelial comparison with preactivated VAV2-NEK3 "
        "units. Kinase priming precedes the pulse, with no particular "
        "phosphosite inferred. Assume rapid recruitment to surface "
        "PRL:2PRLR only, half at 1 U, dilute relative to receptors. "
        "Borrow TRIO exchange 1/(U² T) and release GDP."
    )


gef = cell.stock(cytosol, "active_vav2_nek3_units", U)
parts: tuple[Component, ...] = (
    ProlactinExchange(enzyme=gef, anchor=ready, substrate=inactive, product=rac, donor=gtp, released=gdp),
    synthesis(gef, 0 * U / T, source="Optional effective supply of primed units."),
    degradation(gef, 0.1 / T, source="Assume 10 T competence as for TRIO."),
)
start: dict[Stock, Quantity] = {gef: 0 * U}
