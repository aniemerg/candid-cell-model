"""Q96ST3. PMID 16103876 supports mSin3 association with
Mnt in resting mouse fibroblasts. PMC7029127 supports MNT
autorepression. Assume the SIN3A-bearing complex can dock on
the already occupied human MNT promoter and must detach before
MNT-MAX release. Resolve retention only, without adding histone
turnover or extrapolating to a stimulated cell-cycle state.

At fixed promoter weight compare delayed MNT template return
and SIN3A available for ING2. Count one each MNT, MAX, site
and SIN3A set in retained. Borrow 1 T unit capture and 2 T
residence from MNT-MAX. Other promoter-bound readers unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_mnt import blocked
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_sin3a import complex_free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


retained = cell.stock(nucleus, "mnt_promoter_mnt_max_sin3a", U)
parts: tuple[Component, ...] = (
    Access(pool=blocked).named("mnt_max_promoter_access"),
    CapPartner(cap=blocked, partner=complex_free, occupied=retained,
               association=1 / (U * T)).named("mnt_sin3a_contact"),
)
start: dict[Stock, Quantity] = {retained: 0 * U}
