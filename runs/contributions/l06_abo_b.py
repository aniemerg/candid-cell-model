"""Human-GEM 2.2.0 MAR00868 (CC BY 4.0). Resolve Golgi donors.
Compare nLc4Cer and Lewis b production under a secretor pulse
with or without active ABO B transferase. From Lc3Cer retain one
backbone, two galactoses and one fucose per completed B glycolipid.
Keep glycopeptide type 1 H separate from fucosylated Lc4Cer.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_b3galt5 import b3galt5, gal, golgi_stock, udp
from runs.contributions.l02_b4galt3 import LipidTransfer, lc3
from runs.contributions.l02_fut3 import fut2, gdp, lumen
from runs.protein_turnover import degradation, synthesis


class TypeOneLipid(LipidTransfer):
    source = (
        "PMID 19136585 supports B3GALT5 type 1 lipid extension. "
        "NBK579929 supports epithelial FUT2 and H-dependent ABO "
        "specificity. Select B transferase for terminal alpha1,3 Gal. "
        "Assume compatible Golgi exposure, dilute 1/(U² T) scale "
        "as for nLc4Cer synthesis. Buffer metals and protons."
    )


lc4 = golgi_stock("lc4cer")
h = golgi_stock("iv2_fuc_lc4cer")
b = golgi_stock("type_1_b_glycolipid")
active = golgi_stock("active_abo_b_transferase")
parts: tuple[Component, ...] = (
    TypeOneLipid(active=b3galt5, site=lc3, donor=gal, product=lc4, released=udp).named("b3galt5_lc4"),
    TypeOneLipid(active=fut2, site=lc4, donor=lumen, product=h, released=gdp).named("fut2_lc4"),
    TypeOneLipid(active=active, site=h, donor=gal, product=b, released=udp).named("abo_b_type1"),
    synthesis(active, 0 * U / T, source="Optional competent B allele product in epithelial Golgi."),
    degradation(active, 0.05 / T, source="Borrow illustrative B4GALNT1 20 T residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (lc4, h, b, active)}
