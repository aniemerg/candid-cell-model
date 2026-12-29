"""PMID 15213396, PMC3839082. Human hCINAP binds the coilin
C-terminal region. PMID 11641277 places the SMN contact in that
region too. Test steric exclusion on an exposed tail, an assumption
rather than evidence of identical contacts. Cajal body counts in
cultured cells do not calibrate this fraction. Assume binding makes
AK6 unavailable for RPS14 capture and the free adenylate buffer.
Compare SMN retention at fixed site supply with variable nuclear
AK6. Count one tail and one AK6 in each occupied site.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_coil import Access, CajalRecruitment, sites
from runs.contributions.l10_ak6 import active
from runs.nuclear_inventory import cell, nucleus


class CoilContact(CajalRecruitment):
    source = (
        "Borrow SMN residence 2 T. Assume 1 T capture per site at 1 U "
        "nuclear AK6. l05_rps14 owns shared allocation of free AK6."
    )


occupied = cell.stock(nucleus, "coilin_cinap", U)
parts: tuple[Component, ...] = (
    Access(pool=sites).named("coilin_tail_access"),
    CoilContact(cap=active, partner=sites, occupied=occupied, association=1 / (U * T)),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
