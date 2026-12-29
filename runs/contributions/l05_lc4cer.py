"""Human-GEM MAR00860 and MAR08262. Q9Y2C3 lists Lc3Cer as
a B3GALT5 acceptor. l06_abo_b already owns both Lc4Cer and type
I H synthesis using Golgi donors. Follow those lipids through FUT3
alpha1,4-fucosylation of GlcNAc, keeping them apart from the
l02_fut3 termini. NBK579929, type 1 Lewis determinants.

At matched B3GNT5 and B3GALT5 compare B transferase use and FUT8
donor access with variable FUT3. Retain one ceramide per product.
Count one fucose on Lewis a and two on Lewis b from the original
Lc4Cer. GDP is returned once per transfer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_b4galt3 import LipidSiteAccess, LipidTransfer
from runs.contributions.l02_fut3 import fut3
from runs.contributions.l06_abo_b import lc4, h, gdp, golgi_stock, lumen


class LactoLewis(LipidTransfer):
    source = (
        "Assume dilute lipid loads relative to the FUT3 1 U midpoint "
        "and use the l06_abo_b 1/(U² T) transfer coefficient."
    )


a = golgi_stock("lewis_a_lc4cer")
b = golgi_stock("lewis_b_lc4cer")
parts: tuple[Component, ...] = (
    LipidSiteAccess(lipid=lc4).named("lc4cer_access"),
    LipidSiteAccess(lipid=h).named("fuc_lc4cer_access"),
    LactoLewis(active=fut3, site=lc4, product=a, donor=lumen, released=gdp).named("lc4cer_lea"),
    LactoLewis(active=fut3, site=h, product=b, donor=lumen, released=gdp).named("lc4cer_leb"),
)
start: dict[Stock, Quantity] = {a: 0 * U, b: 0 * U}
