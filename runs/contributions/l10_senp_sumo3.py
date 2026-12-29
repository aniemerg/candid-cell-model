"""R-HSA-2993763. Reassign part of the mature SUMO3 pulse to
precursor and vary SENP activity. Count every cleavage as one tail
equivalent and one SUMO3 now eligible for SAE1/UBA2, tracking the
modifier through E1, UBC9 and receptor attachment. No ATP debit
until charging. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_senp import senp1, senp2, senp5
from runs.contributions.l10_senp_sumo2 import SumoTwoProcessing
from runs.contributions.l10_sumo3 import mature
from runs.nuclear_inventory import cell, nucleus


class SumoThreeProcessing(SumoTwoProcessing):
    source = (
        "R-HSA-2993763. SENP1, SENP2 and SENP5 are alternatives. "
        "Human catalytic domains PMID 17591783 support preferential "
        "endopeptidase activity of SENP1. Assume half the SUMO2 "
        "SENP1 rate and one third its SENP2/5 rates for this dilute "
        "cohort. Share existing nuclear enzyme supply and turnover."
    )


precursor = cell.stock(nucleus, "sumo3_precursor", U)
tail = cell.stock(nucleus, "sumo3_tail_equivalents", U)
processing = SumoThreeProcessing(
    first=senp1, second=senp2, fifth=senp5, substrate=precursor, product=mature, peptide=tail,
    k1=0.5 / (U * T), k2=0.25 / (U * T), k5=0.125 / (U * T),
)
parts: tuple[Component, ...] = (processing,)
start: dict[Stock, Quantity] = {precursor: 0 * U, tail: 0 * U}
