"""Human-GEM 2.2.0 MAR05459, retain the 1:1 equation but
select LAT2/CD98hc (Q9UHI5/P08195) based on human selectivity
data PMC8670485. Glycine and glutamine are poor substrates for
the proposed LAT1. Assume the two LAT2 substrates can counterflow
directly as in PMID 11847106 obligatory system L exchange.

At matched SNAT1 input vary extracellular glycine and compare QARS1
charging and GART substrate. Each glycine entering costs one free
glutamine. No sodium movement or consumption of the carrier.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_grin1 import glycine as gly_o
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l05_snat1 import glutamine, outside
from runs.contributions.l11_lat2 import NeutralExchange, carrier


class GlycineGlutamine(NeutralExchange):
    source = (
        "Use the LAT2 leucine ports for glycine and alanine ports "
        "for glutamine. Borrow the 0.5/(U² T) low occupancy coefficient "
        "and equal volumes. Neglect competition with leucine exchange "
        "in this dilute limit. The original surface cohort owns supply."
    )


route = GlycineGlutamine(carrier=carrier, leu_in=glycine, leu_out=gly_o,
                         ala_in=glutamine, ala_out=outside)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
