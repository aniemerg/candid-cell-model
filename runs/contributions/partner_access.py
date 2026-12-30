"""Allocate existing free pools once across native uses and new contacts.

Each had a single original withdrawal. Use the shared illustrative ceiling
of 2/T times free amount, with proportional grants. This can limit the
original demand on its own when it exceeds the assumed ceiling.
"""
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep44 import free as pool_cep44
from runs.contributions.l04_cnot2 import second as pool_cnot2
from runs.contributions.l12_dctn2 import p50 as pool_dctn2
from runs.contributions.l04_ints9 import ints4 as pool_ints4
from runs.contributions.l04_sf3b1 import sf3b1 as pool_sf3b1
from runs.contributions.l07_zgpat import zgpat as pool_zgpat
from runs.contributions.l07_zhx1 import chain as pool_zhx1
from runs.contributions.l07_ell_sec import ell as pool_ell
from runs.contributions.l06_wdr4 import reader as pool_wdr4


parts = (
    Access(pool=pool_cep44).named("partner_existing_cep44_access"),
    Access(pool=pool_cnot2).named("partner_existing_cnot2_access"),
    Access(pool=pool_dctn2).named("partner_existing_dctn2_access"),
    Access(pool=pool_ints4).named("partner_existing_ints4_access"),
    Access(pool=pool_sf3b1).named("partner_existing_sf3b1_access"),
    Access(pool=pool_zgpat).named("partner_existing_zgpat_access"),
    Access(pool=pool_zhx1).named("partner_existing_zhx1_access"),
    Access(pool=pool_ell).named("partner_existing_ell_access"),
    Access(pool=pool_wdr4).named("partner_existing_wdr4_access"),
)
start = {}
