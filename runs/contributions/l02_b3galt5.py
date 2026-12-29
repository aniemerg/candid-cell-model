"""Q9Y2C3 RHEA:41996, PMIDs 10406968 and 10837462.

For a globo-series pulse (doi:10.1111/febs.12559) route Golgi
LacCer through A4GALT, B3GALNT1 and B3GALT5 in that order. Use
two UDP-Gal and one UDP-GalNAc per completed backbone. Each
glycosylation produces UDP. A4GALT competes with GM3 and Lc3Cer
production. Keep the Golgi Gb3 precursor separate from lysosomal
Gb3 in l09_gla until membrane delivery is addressed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_galnt1 import donor as galnac
from runs.contributions.l02_b4galt3 import LipidTransfer, laccer
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l12_lactose import gal
from runs.protein_turnover import degradation, synthesis


gb3 = golgi_stock("gb3cer")
gb4 = golgi_stock("gb4cer")
gb5 = golgi_stock("gb5cer")
a4galt = golgi_stock("active_a4galt")
b3galnt1 = golgi_stock("active_b3galnt1")
b3galt5 = golgi_stock("active_b3galt5")
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {gb3: 0 * U, gb4: 0 * U, gb5: 0 * U}
# Match the low-occupancy transfer law of the competing branches.
# Provide the entry enzyme only in the globo-series comparison.
for name, enzyme, site, donor, product, amount in (
    ("a4galt_gb3", a4galt, laccer, gal, gb3, 0),
    ("b3galnt1_gb4", b3galnt1, gb3, galnac, gb4, 1),
    ("b3galt5_gb5", b3galt5, gb4, gal, gb5, 1),
):
    parts += (
        LipidTransfer(active=enzyme, donor=donor, site=site, product=product, released=udp).named(name),
        synthesis(enzyme, amount * 0.05 * U / T, source="Balance the assumed initial Golgi cohort."),
        degradation(enzyme, 0.05 / T, source="Borrow B4GALT3 mean 20 T lifetime."),
    )
    start[enzyme] = amount * U
