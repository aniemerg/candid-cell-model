"""Human-GEM 2.2.0 MAR00843 (CC BY 4.0), O96024. Route the
reaction at the Golgi like the GM2 to GM1 branch. At fixed GD3
compare GT3 and GT1b delivery for MAG as UDP-Gal varies. Each
completed route retains one backbone, returns two UDP and one CMP
and gains one terminal sialate. No cytosolic nucleotide shortcut.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_b4galt3 import LipidSiteAccess, LipidTransfer
from runs.contributions.l02_wscd1 import b4galnt1, b3galt4, cmp, gal, galnac, golgi_stock, sialic, udp
from runs.contributions.l11_st3gal3 import active as st3gal3
from runs.contributions.l11_st8sia5 import gd3, gt1b


class GanglioExtension(LipidTransfer):
    source = (
        "PMC3425327 Fig 1 b-series order. Select ST3GAL3 from "
        "the mouse brain terminal transfer alternatives (PMID "
        "22735313), assuming compatible human Golgi exposure. "
        "Match GA2 branch dilute GalNAc and Gal addition at 0.25 "
        "and 1/(U² T), respectively. Assume terminal transfer at "
        "1/(U² T) with protons and metals buffered."
    )


gd2 = golgi_stock("gd2")
gd1b = golgi_stock("gd1b")
parts: tuple[Component, ...] = (
    LipidSiteAccess(lipid=gd3).named("golgi_gd3_access"),
    GanglioExtension(active=b4galnt1, site=gd3, donor=galnac, product=gd2,
                     released=udp, activity=0.25 / (U * U * T)).named("b4galnt1_gd2"),
    GanglioExtension(active=b3galt4, site=gd2, donor=gal, product=gd1b,
                     released=udp).named("b3galt4_gd1b"),
    GanglioExtension(active=st3gal3, site=gd1b, donor=sialic, product=gt1b,
                     released=cmp).named("st3gal3_gt1b"),
)
start: dict[Stock, Quantity] = {gd2: 0 * U, gd1b: 0 * U}
