"""Q9NQX7. PMID 19366692 supports BRI3 association with intact
APP and little binding to the released C-terminal stub. Restrict
to a co-resident endomembrane pulse. Compare soluble ectodomain
release with equal starting intact APP. Free APP plus held plus
shed counts all original N termini, including occupied molecules.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_bace1 import app
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Bri3Association(InhibitorBinding):
    source = (
        "Assume one binding-competent membrane BRI3 per intact APP "
        "temporarily masks access for shedding. Borrow secretase "
        "docking 1/(U T) and assume twice its residence, off 0.5/T. "
        "BRI3 maturation and further trafficking unresolved."
    )


free = cell.stock(cytosol, "endomembrane_itm2c", U)
held = cell.stock(cytosol, "itm2c_intact_app", U)
parts: tuple[Component, ...] = (
    Bri3Association(inhibitor=free, partner=app, bound=held),
    Access(pool=app).named("intact_app_access"),
    Access(pool=free).named("membrane_itm2c_access"),
    synthesis(free, 0 * U / T, source="Optional membrane cohort only."),
    degradation(free, 0.1 / T, source="Assume BACE1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
