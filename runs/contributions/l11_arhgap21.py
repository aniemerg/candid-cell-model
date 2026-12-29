"""Recruit ARHGAP21 from cytosol to active Golgi ARF1.

Compare COPI loading and CDC42-dependent Arp2/3 recruitment as GAP
supply varies. Count the contact once in both ARF1-GTP and GAP totals.
Only CDC42 loses terminal phosphate during catalysis.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arf1 import active
from runs.contributions.l11_arhgap1 import EndosomalGapRecruitment, EndosomeCdc42Reset, gtp, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiTargeting(EndosomalGapRecruitment):
    source = (
        "Q5T5U3 PMID 15793564 Golgi recruitment of ARHGAP21 by ARF1. "
        "Use the targeting position for one ARF1-GTP in place of Rab11. "
        "Assume mutual exclusion with coatomer, 1/(U T) association "
        "and 0.5/T release, as for p50RhoGAP."
    )


class GolgiReset(EndosomeCdc42Reset):
    source = (
        "PMID 20525016 Golgi-associated CDC42 regulation. Assume "
        "unbound CDC42 exchanges rapidly with the Golgi-accessible "
        "fraction. Borrow 1/(U T) p50RhoGAP hydrolysis and buffer "
        "water. No direct motor or geometry term."
    )


free = cell.stock(cytosol, "free_arhgap21", U)
local = cell.stock(cytosol, "golgi_arf1_gtp_arhgap21", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("arhgap21_capture_or_loss"),
    GolgiTargeting(rab=active, free=free, held=local),
    GolgiReset(enzyme=local, active=gtp, resting=gdp, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Optional cohort. Hepatocyte total does not specify active fraction."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime with protection on ARF1."),
)
start: dict[Stock, Quantity] = {free: 0 * U, local: 0 * U}
