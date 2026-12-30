"""Allocate existing free pools once across native uses and new contacts.

Each had a single original withdrawal. Use the shared illustrative ceiling
of 2/T times free amount, with proportional grants. This can limit the
original demand on its own when it exceeds the assumed ceiling.
"""
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep44 import free as pool_cep44
from runs.contributions.l04_cnot2 import second as pool_cnot2
from runs.contributions.l01b_dctn6_dctn5 import p25 as pool_dctn5
from runs.contributions.l12_dctn2 import p50 as pool_dctn2
from runs.contributions.l02_pfdn1 import one as pool_pfdn1
from runs.contributions.l01_rabif import factor as pool_rabif
from runs.contributions.l11_scoc import monomer as pool_scoc
from runs.contributions.l04_ints9 import ints4 as pool_ints4
from runs.contributions.l04_prpf4 import three as pool_prpf3
from runs.contributions.l04_raly import raly as pool_raly
from runs.contributions.l04_ils import tfip11 as pool_tfip11
from runs.contributions.l07_cenph import h as pool_cenph
from runs.contributions.l04_gpkow import free as pool_gpkow
from runs.contributions.l04_major_b import mfap1 as pool_mfap1
from runs.contributions.l04_prpf18 import free as pool_prpf18
from runs.contributions.l04_sf3b1 import sf3b1 as pool_sf3b1
from runs.contributions.l04_snrpb2 import b as pool_snrpb2
from runs.contributions.l07_zgpat import zgpat as pool_zgpat
from runs.contributions.l07_zhx1 import chain as pool_zhx1
from runs.contributions.l03_nrf1 import single as pool_nrf1
from runs.contributions.l07_ell_sec import ell as pool_ell
from runs.contributions.l06_wdr4 import reader as pool_wdr4


parts = (
    Access(pool=pool_cep44).named("partner_existing_cep44_access"),
    Access(pool=pool_cnot2).named("partner_existing_cnot2_access"),
    Access(pool=pool_dctn5).named("partner_existing_dctn5_access"),
    Access(pool=pool_dctn2).named("partner_existing_dctn2_access"),
    Access(pool=pool_pfdn1).named("partner_existing_pfdn1_access"),
    Access(pool=pool_rabif).named("partner_existing_rabif_access"),
    Access(pool=pool_scoc).named("partner_existing_scoc_access"),
    Access(pool=pool_ints4).named("partner_existing_ints4_access"),
    Access(pool=pool_prpf3).named("partner_existing_prpf3_access"),
    Access(pool=pool_raly).named("partner_existing_raly_access"),
    Access(pool=pool_tfip11).named("partner_existing_tfip11_access"),
    Access(pool=pool_cenph).named("partner_existing_cenph_access"),
    Access(pool=pool_gpkow).named("partner_existing_gpkow_access"),
    Access(pool=pool_mfap1).named("partner_existing_mfap1_access"),
    Access(pool=pool_prpf18).named("partner_existing_prpf18_access"),
    Access(pool=pool_sf3b1).named("partner_existing_sf3b1_access"),
    Access(pool=pool_snrpb2).named("partner_existing_snrpb2_access"),
    Access(pool=pool_zgpat).named("partner_existing_zgpat_access"),
    Access(pool=pool_zhx1).named("partner_existing_zhx1_access"),
    Access(pool=pool_nrf1).named("partner_existing_nrf1_access"),
    Access(pool=pool_ell).named("partner_existing_ell_access"),
    Access(pool=pool_wdr4).named("partner_existing_wdr4_access"),
)
start = {}
