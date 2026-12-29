"""Basal RAB23-GTP availability for KIF17-dependent receptor entry.

Q96CN4, PMID 17646400 supports EVI5L GAP activity toward RAB23
and a role in ciliogenesis. Assume access to the preloaded RAB23
cohort of l12_kif17. Hydrolysis limits subsequent DRD1 launches
without recalling a receptor already in transit.

Compare receptor delivery and IFT-B availability at equal RAB23
input and variable EVI5L. One GDP remains bound and one phosphate
is released per event. Close the pulse before further exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tbc1d30 import TbcThirtyReset, phosphate_c
from runs.contributions.l12_kif17 import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab23Reset(TbcThirtyReset):
    source = (
        "Borrow TBC1D30 dilute 1/(U T) activity per active GAP "
        "without assuming equal in vivo specificity. Buffer water."
    )


gap = cell.stock(cytosol, "basal_active_evi5l", U)
resting = cell.stock(cytosol, "basal_rab23_gdp", U)
parts: tuple[Component, ...] = (
    Rab23Reset(gap=gap, loaded=rab, reset=resting, pi=phosphate_c),
    synthesis(gap, 0 * U / T, source="Optional mature EVI5L supply at the ciliary base."),
    degradation(gap, 0.1 / T, source="Borrow TBC1D30 active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {gap: 0 * U, resting: 0 * U}
