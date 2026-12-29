"""Q96EP1. doi:10.1038/ng1538 supports Chfr-dependent Aurora A
ubiquitination in mammalian systems. Restrict to a conditional
post-envelope-breakdown pool as in l10_aurka_sumo. Only a mobile
CHFR fraction is considered. Exclude interphase PML-body material.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_fbxl7 import client, tagged
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AuroraRecognition(PerRecognition):
    source = (
        "Borrow reversible recognition kinetics of l09_btrc, "
        "1/(U T) capture and 0.5/T release. Assume the l09_fbxl7 "
        "precharged donor package commits one client with intact "
        "CHFR release in 1 T at unit donor. No E2 identity assigned."
    )


active = cell.stock(cytosol, "mitotic_mobile_chfr", U)
bound = cell.stock(cytosol, "chfr_aurka", U)
parts: tuple[Component, ...] = (
    AuroraRecognition(ligase=active, client=client, bound=bound, package=donor, tagged=tagged),
    Access(pool=active).named("chfr_access"),
    Access(pool=bound).named("chfr_aurka_access"),
    synthesis(active, 0 * U / T, source="Closed pulse of mobile mitotic CHFR."),
    degradation(active, 0.1 / T, source="Assume free 10 T lifetime as for mitotic APC."),
)
# Bound counts toward both CHFR and Aurora A, unavailable for spindle recruitment.
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
