"""PMID 11641277. Coilin interacts with SMN and recruits it to
Cajal bodies. Count exposed coilin sites within the nuclear compartment.
Resolve one accessible SMN slot per site only after cargo release.
Assume body-bound SMN cannot shuttle until it dissociates.

At matched U1 and U2 import compare low and high accessible site
supply for cytosolic Sm loading. Count retained SMN with nuclear
reserve and existing cytosolic complexes, and occupied plus free sites
as a closed cohort. No new SMN synthesis or catalytic snRNA step.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_strap import reserve
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CajalRecruitment(CapPartner):
    source = (
        "Assume 1 T capture at 0.25 U accessible sites and 2 T "
        "residence, matching STRAP-dependent return."
    )


sites = cell.stock(nucleus, "accessible_coilin_sites", U)
retained = cell.stock(nucleus, "coilin_smn", U)
parts: tuple[Component, ...] = (
    Access(pool=reserve).named("nuclear_smn_access"),
    CajalRecruitment(cap=reserve, partner=sites, occupied=retained, association=4 / (U * T)),
)
start: dict[Stock, Quantity] = {sites: 0.25 * U, retained: 0 * U}
