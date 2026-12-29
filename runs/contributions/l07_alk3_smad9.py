"""OPM-P36894-O15198. Active ALK3 promotes Smad8 phosphorylation
and Smad4 binding in the mouse study PMID 10814522. Apply to human
SMAD9 in the ALK3-containing BMP2 receptor scenario of l01_neo1.
Treat type II receptor priming as implicit in competent units.

At equal exported SMAD9 and BMP2 pulse compare increased SOSTDC1
with the untrapped case. Receptor occupancy can now change shared
SMAD4 allocation via both SMAD1 and SMAD9. Retain the occupied unit,
consume two ATP per dual mark and reuse the ALK2/6 substrate budget.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l06_sostdc1 import bound, atp_c, adp_c
from runs.contributions.l07_alk6_smad1 import Alk6SmadOne
from runs.contributions.l07_smad9 import nine_free, marked


class Alk3SmadNine(Alk6SmadOne):
    source = (
        "Borrow BMP2-SMAD1 unit activity of 1/(U² T) for the "
        "low substrate regime without inferring an ALK3 preference."
    )


parts: tuple[Component, ...] = (
    Alk3SmadNine(kinase=bound, resting=nine_free, marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
