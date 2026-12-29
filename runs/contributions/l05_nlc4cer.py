"""Human-GEM MAR00875 and MAR00883. Resolve the Golgi-facing
B4GALT3/4 product as nLc4Cer, distinct from type 1 Lc4Cer.
Select FUT1 and B allele transferase on type 2 H per NBK579929.
Assume the same dilute kinetics as l06_abo_nlc6 and no transfer
to the lysosomal FUCA1 cohort over this interval.

Compare nLc5Cer and extended B formation as FUT1 availability
varies. Count one backbone, one GDP-fucose and two UDP-Gal
from Lc3Cer to this short B product. Return all three nucleotides.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_b4galt3 import LipidSiteAccess, nlc4
from runs.contributions.l06_abo_nlc6 import TypeTwoLipid, active, fut1, gal, gdp, golgi_stock, lumen, udp


h = golgi_stock("iv2_fuc_nlc4cer")
b = golgi_stock("type_2_b_glycolipid")
parts: tuple[Component, ...] = (
    LipidSiteAccess(lipid=nlc4).named("nlc4cer_access"),
    TypeTwoLipid(active=fut1, site=nlc4, donor=lumen, product=h, released=gdp).named("fut1_nlc4"),
    TypeTwoLipid(active=active, site=h, donor=gal, product=b, released=udp).named("abo_b_nlc4"),
)
start: dict[Stock, Quantity] = {h: 0 * U, b: 0 * U}
