"""Allocate existing free pools once across native uses and new contacts.

Each had a single original withdrawal. Use the shared illustrative ceiling
of 2/T times free amount, with proportional grants. This can limit the
original demand on its own when it exceeds the assumed ceiling.
"""
from runs.contributions.l09_turnover import Access
from runs.contributions.l04_sf3b1 import sf3b1 as pool_sf3b1
from runs.contributions.l07_zhx1 import chain as pool_zhx1
from runs.contributions.l07_ell_sec import ell as pool_ell
from runs.contributions.l06_wdr4 import reader as pool_wdr4


parts = (
    Access(pool=pool_sf3b1).named("partner_existing_sf3b1_access"),
    Access(pool=pool_zhx1).named("partner_existing_zhx1_access"),
    Access(pool=pool_ell).named("partner_existing_ell_access"),
    Access(pool=pool_wdr4).named("partner_existing_wdr4_access"),
)
start = {}
