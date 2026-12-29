"""Adapt Human-GEM 2.2.0 MAR03919 (CC BY 4.0), RHEA:67443.
Human ACY1 substrate comparison (PMID 9518469) ranks N-acetyl-L-Met
above N-acetyl-L-Ala. Assume twice the alanine turnover in the dilute
regime, giving 1/T hydrolysis at 0.25 U active zinc dimer. Retain
the model reverse direction and illustrative 1% reverse bias at unit
pools. Buffer water. Both substrates see the same active dimer and
acetate. MARS1 uses released Met. Sum free and acetylated Met before
accounting for other inputs and charging.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l06_acy1 import active, acetate
from runs.contributions.l04_elp3 import met
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethionineSalvage(Component):
    # Same two reactions as l06_acy1.AlanineSalvage at twice its rates. A
    # subclass cannot change a rate its parent's cycles already read, so
    # the kinetics are restated here with this substrate's values.
    source = __doc__
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    activity = parameter(4 / (U * T), nonnegative=True)
    reverse = parameter(0.04 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=reverse * enzyme * acetate * amino,
        per_cycle=[spend(1, acetate), spend(1, amino), form(1, substrate)],
        publish_extent=True,
    )
    hydrolyze = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, amino), form(1, acetate)],
        publish_extent=True,
    )


class SalvageAccess(Component):
    source = "Allow two pool turnovers per T across competing draws."
    pool: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)


acetylmet = cell.stock(cytosol, "n_acetyl_l_methionine", U)
parts: tuple[Component, ...] = (
    MethionineSalvage(enzyme=active, substrate=acetylmet, amino=met, acetate=acetate).named("acy1_met"),
    SalvageAccess(pool=acetate).named("cytosolic_acetate_access"),
    SalvageAccess(pool=met).named("cytosolic_met_access"),
)
start: dict[Stock, Quantity] = {acetylmet: 0 * U}
