"""R-HSA-2990842. Remove a dipeptide from each SUMO2 precursor.

PMID 17591783 human SENP profiling supports SENP1 > SENP2 > SENP5
for this cut and preferential SUMO2 processing by SENP2 and SENP5.
Use the same nuclear-accessible proteases as SUMO1 including nucleolar
access. Assume dilute precursors. Mature SUMO2 competes with SUMO1
and SUMO3 at E1 and can then supply the passenger complex and RXR.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_senp import senp1, senp2, senp5
from runs.contributions.l10_sumo2 import mature
from runs.nuclear_inventory import cell, nucleus


class SumoTwoProcessing(Component):
    source = (
        "Retain the SUMO1 SENP1 rate scale and increase SENP2 and "
        "SENP5 coefficients by half to encode the reported preference. "
        "The factors are illustrative, not measured catalytic efficiencies."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    k1 = parameter(1 / (U * T), nonnegative=True)
    k2 = parameter(0.75 / (U * T), nonnegative=True)
    k5 = parameter(0.375 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=(k1 * first + k2 * second + k5 * fifth) * substrate,
        per_cycle=[move(1, substrate, product), form(1, peptide)],
        publish_extent=True,
    )


precursor = cell.stock(nucleus, "sumo2_precursor", U)
tail = cell.stock(nucleus, "sumo2_dipeptide", U)
processing = SumoTwoProcessing(
    first=senp1, second=senp2, fifth=senp5, substrate=precursor, product=mature, peptide=tail,
)
parts: tuple[Component, ...] = (processing,)
start: dict[Stock, Quantity] = {precursor: 0 * U, tail: 0 * U}
