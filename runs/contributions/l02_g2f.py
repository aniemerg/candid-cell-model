"""Human-GEM MAR07334. Resolve the two caps of a core-fucosylated
biantennary reporter instead of dissociating the arms. Select human
ST6GAL1. PMID 19772356 demonstrates preferential alpha1,3-Man arm
sialylation on Fc and released glycans. Follow this order for the
reporter, with a hypothetical twofold slower second transfer.

Vary CMP-Neu5Ac supply at matched FUT8 product and compare secreted
mono- and disialylated sites. Count G0F through all exits once for
core fucose. Each G1F costs one UDP-Gal, all subsequent states two.
One CMP per cap, including both on PA6. No inference about uptake
or conversion to a free cytosolic glycan.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_fut8 import g0f
from runs.contributions.l02_st6gal1 import Alpha26Antenna, active, donor, cmp, golgi_stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_b4galt1 import GalTransfer, free, gal, udp
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BiantennaryGalactose(GalTransfer):
    source = "Assume B4GALT1 unit-site kinetics, two equivalent ends first and one remaining."


g1, g2, mono, pa6 = tuple(golgi_stock(x) for x in ("g1f", "g2f", "g2fs1_alpha26", "g2fs2_alpha26"))
exits = tuple(cell.stock(cytosol, "secreted_" + name, U) for name in ("g2f", "g2fs1_26", "g2fs2_26"))
parts: tuple[Component, ...] = (
    BiantennaryGalactose(active=free, donor=gal, acceptor=g0f, product=g1,
                         released=udp, activity=2/(U*U*T)).named("g0f_first_gal"),
    BiantennaryGalactose(active=free, donor=gal, acceptor=g1, product=g2, released=udp).named("g1f_second_gal"),
    Alpha26Antenna(active=active, donor=donor, acceptor=g2, product=mono, released=cmp).named("g2f_first_cap"),
    Alpha26Antenna(active=active, donor=donor, acceptor=mono, product=pa6,
                   released=cmp, activity=0.5/(U*U*T)).named("g2f_second_cap"),
    Access(pool=g2).named("g2f_access"),
    Access(pool=mono).named("g2fs1_access"),
    # Assume equal 2 T dispatch once the two galactoses are present.
    *(SurfaceDelivery(arrived=before, exposed=after).named(f"g2f_exit_{i}")
      for i, (before, after) in enumerate(zip((g2, mono, pa6), exits))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (g1, g2, mono, pa6, *exits)}
