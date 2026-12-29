"""B4GALT1 adds galactose to the Fringe product on Golgi NOTCH1.

At matched pre-NOTCH1 and Fringe vary Golgi UDP-galactose or B4GALT1
and compare the galactose-extended and GlcNAc forms reaching furin and
the surface, and UDP-galactose left for lactose and LacNAc clients.
Each transfer uses one UDP-Gal and leaves one Golgi UDP. The receptor
keeps the sugar through cleavage and export. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_notch_fringe import galactosylated, marked
from runs.contributions.l03_dystroglycan import udp
from runs.contributions.l12_lactose import GalTransfer, free, gal


class NotchGalactose(GalTransfer):
    source = (
        "R-HSA-1912352 P15291 on P46531. PMID 10935626 mammalian Notch1 "
        "O-fucose is extended on EGF repeats, PMID 11707585 Fringe "
        "modulation of Jagged1-induced signaling needs "
        "beta4-galactosyltransferase-1. Only the GlcNAc-bearing Fringe "
        "product is an acceptor. Use the shared free Golgi B4GALT1 and "
        "UDP-Gal pool with the 1/(U² T) dilute transfer of the LacNAc "
        "client, one reporter site per receptor. Sialic acid addition "
        "omitted. Transfer competes with furin for the acceptor, a "
        "rate stand-in for Golgi order. The DLL1 capture of the "
        "extended form is set equal to the GlcNAc form in "
        "l02_notch_fringe, assumed, since the galactose requirement "
        "was shown for Jagged1 and no Jagged contact uses these forms."
    )


parts: tuple[Component, ...] = (
    NotchGalactose(active=free, donor=gal, acceptor=marked, product=galactosylated,
                   released=udp).named("l11b_notch1_b4galt1"),
)
start: dict[Stock, Quantity] = {}
