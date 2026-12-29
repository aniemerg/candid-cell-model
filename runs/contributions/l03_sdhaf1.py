"""A6NFY7, PMID 26749241. Human work links impaired
SDHAF1 engagement to LONP1-mediated loss of SDHB. Transfer
the competition to normal unassembled matrix SDHB. Restrict
LONP1 capture to the free apo fraction before Fe-S acquisition.
l02_hscb holds SDHB during explicit recruitment and l06_samd4a
also offers a rapid maturation route from the same apo stock.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_lonp1 import LonCapture, lon, atp_m, adp_m, phosphate
from runs.contributions.l06_samd4a import apo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class OrphanRelayLoss(LonCapture):
    source = (
        "Use ALDH18A1 capture and release rates. Assume one free "
        "apo chain per LONP1 assembly and one ATP minimum per "
        "digestion. Hold SDHAF1-bound and mature chains protected."
    )


bound = cell.stock(matrix, "lon_bound_apo_sdhb", U)
retired = cell.stock(matrix, "retired_apo_sdhb", U)
parts: tuple[Component, ...] = (
    OrphanRelayLoss(protease=lon, client=apo, held=bound, retired=retired,
                    atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=bound).named("lon_apo_sdhb_access"),
)
# At fixed SDHB message and clusters vary SDHAF1. Compare
# fumarate output and available LONP1. Neither bound nor retired
# apo chains count against Fe-S inventories.
start: dict[Stock, Quantity] = {bound: 0 * U, retired: 0 * U}
