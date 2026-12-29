"""Conditional NMRK2 in a muscle-like riboside salvage pulse.

RHEA:14017. Tempel et al. PMID 17914902 Table 1, purified human Nrk2,
NR with ATP: Km 0.19 mM, kcat 0.75/s. The 30 mM NR Km used GTP and
belongs to a different donor condition. Restrict to the ATP route.
Borrow l05_nmnat2 local 0.1 mM per U, giving 1.9 U NR half saturation.
Supply cytosolic NMN to NMNAT2, NMNAT3 and nuclear delivery. Compete
with l03_nqo2 NMRK1 for exactly the same free riboside.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_nqo2 import nr
from runs.contributions.l06_nudt12 import released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibosidePhosphorylation(Component):
    source = (
        "Assume independent ATP occupancy at 1 U half saturation, "
        "with buffered Mg and protons. Use 1/T maximal turnover "
        "as in NMNAT2 since T has no conversion to seconds."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    salvage = cycle(
        rate=turnover * enzyme * substrate / (1.9 * U + substrate) * atp / (1 * U + atp),
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nmrk2", U)
reaction = RibosidePhosphorylation(
    enzyme=active, substrate=nr, product=released, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=nr).named("nicotinamide_riboside_access"),
    synthesis(active, 0 * U / T, source="Optional muscle-like active cohort."),
    degradation(active, 0.05 / T, source="Borrow NMRK1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
