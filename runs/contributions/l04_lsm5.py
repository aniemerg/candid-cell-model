"""PMID 22001694 reports distinct LSm57, LSm657 and LSm23-657
assemblies. Borrow the grouping for a human cytosolic pulse. Permit
exchange of LSM5 with LSM7 before LSM6 recruitment. The existing
LSM2:3 allocation brings these partners into both heptamers.

Compare matched LSM3 and LSM7 with increasing free LSM5 for residual
LSM2:3, U6 loading and ALDH2 decapping. Count one LSM5 in each pair,
trimer, matched set and downstream ring.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_lsm6 as units
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


fifth = cell.stock(cytosol, "available_lsm5", U)
seventh = cell.stock(cytosol, "available_lsm7", U)
parts: tuple[Component, ...] = (
    # Assume the same 1 T unit-pool capture and 2 T residence as LSM2:3.
    CapPartner(cap=fifth, partner=seventh, occupied=units.pair,
               association=1 / (U * T)).named("lsm5_lsm7_pair"),
    Access(pool=units.pair).named("lsm57_access"),
)
start: dict[Stock, Quantity] = {fifth: 0 * U, seventh: 0 * U}
