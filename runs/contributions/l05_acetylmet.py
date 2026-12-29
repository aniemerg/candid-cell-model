"""Adapt Human-GEM 2.2.0 MAR03919 (CC BY 4.0), RHEA:67443.
Human ACY1 substrate comparison (PMID 9518469) ranks N-acetyl-L-Met
above N-acetyl-L-Ala. Assume twice the alanine turnover in the dilute
regime, giving 1/T hydrolysis at 0.25 U active zinc dimer. Retain
the model reverse direction and illustrative 1% reverse bias at unit
pools. Buffer water. Both substrates see the same active dimer and
acetate. MARS1 uses released Met. Sum free and acetylated Met before
accounting for other inputs and charging.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l06_acy1 import AlanineSalvage, active, acetate
from runs.contributions.l04_elp3 import met
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethionineSalvage(AlanineSalvage):
    # The inherited alanine port carries the free amino acid for this substrate.
    source = __doc__


class SalvageAccess(Component):
    source = "Allow two pool turnovers per T across competing draws."
    pool: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)


acetylmet = cell.stock(cytosol, "n_acetyl_l_methionine", U)
parts: tuple[Component, ...] = (
    MethionineSalvage(enzyme=active, substrate=acetylmet, alanine=met, acetate=acetate,
                      activity=4 / (U * T), reverse=0.04 / (U * U * T)).named("acy1_met"),
    SalvageAccess(pool=acetate).named("cytosolic_acetate_access"),
    SalvageAccess(pool=met).named("cytosolic_met_access"),
)
start: dict[Stock, Quantity] = {acetylmet: 0 * U}
