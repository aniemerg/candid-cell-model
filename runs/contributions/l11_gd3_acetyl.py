"""At matched GM3 and CMP-Neu5Ac supply vary Golgi AT-1 and follow
GM2 access and luminal CMP. Acetylated GD3 retains a GM3 backbone,
one extra sialate and one acetyl from the luminal CASD1 reaction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_golgi_at1 import product as acetylated
from runs.contributions.l11_st8sia5 import GdThreeSynthesis, cmp, golgi_stock, precursor, prime


class AcetylatedGdThree(GdThreeSynthesis):
    source = (
        "R-HSA-727759. doi:10.1038/s41467-026-71333-y ST8SIA1 in CHO "
        "cells, SLC33A1 dependence of O-acetylated GD3 and proposed "
        "pathway in Supplementary Fig 24. doi:10.1038/ncomms8673 "
        "CASD1 acetylates CMP-Sia. Assume ST8SIA1 transfers modified "
        "donor to GM3 with the same dilute kinetics as unmodified "
        "donor. Cell-positive fractions cannot fix this rate. Pool "
        "7- and 9-O forms before further processing. Buffer protons."
    )


modified = golgi_stock("mono_o_acetyl_gd3")
parts: tuple[Component, ...] = (
    AcetylatedGdThree(active=prime, donor=acetylated, acceptor=precursor,
                      product=modified, released=cmp),
)
start: dict[Stock, Quantity] = {modified: 0 * U}
