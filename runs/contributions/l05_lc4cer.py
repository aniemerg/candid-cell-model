"""Human-GEM MAR00860 and MAR08262. Q9Y2C3 lists Lc3Cer as
a B3GALT5 acceptor. Follow the Golgi-facing lipid and donor of
l02_b4galt3 through to the Golgi type I H glycolipid. Treat the
cytosolic label of MAR00860 as coarse. Do not spend UDP-Gal without
its existing transport step. Assume FUT2 access in an epithelial
cohort and keep glycolipid termini separate from l02_fut3.type1.

Vary B3GALT5 at matched B3GNT5 supply. Compare B4GALT3-derived
neolacto product and FUT8 donor access. Count one ceramide through
either branch. Each Lc4Cer costs one UDP-Gal and releases UDP.
The H product also costs one GDP-fucose and releases GDP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_b3galt5 import LipidTransfer, b3galt5, gal, golgi_stock, udp
from runs.contributions.l02_b4galt3 import lc3
from runs.contributions.l02_fut3 import TypeOneH, fut2, gdp, lumen


class LactoSeries(LipidTransfer):
    source = (
        "PMID 10406968 and Q9Y2C3. Assume dilute beta1,3 transfer "
        "at the existing Gb4 coefficient 1/(U² T). Buffer protons."
    )


lc4 = golgi_stock("lc4cer")
h = golgi_stock("type1_h_glycolipid")
parts: tuple[Component, ...] = (
    LactoSeries(active=b3galt5, donor=gal, site=lc3, product=lc4, released=udp),
    TypeOneH(active=fut2, site=lc4, product=h, donor=lumen, released=gdp).named("lc4cer_fut2"),
)
start: dict[Stock, Quantity] = {lc4: 0 * U, h: 0 * U}
