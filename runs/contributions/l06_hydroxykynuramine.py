"""Conditional minor branch from the IDO1 5-HTP pulse.
Compare resting MAOA available to serotonin at fixed oxygen.
C10 becomes one C9 amine and CO2. Terminal amine oxidation
returns one ammonium and reduces one MAOA-bound flavin. Retain
C9 product equivalents without resolving subsequent ring closure.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_hydroxyformyl import product
from runs.contributions.l06_trace_amine import TraceAmineTurnover, active, gas, resting, reduced, ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxykynurenineDecarboxylation(TraceAmineTurnover):
    source = (
        "MAR06718 RHEA:31221. DDC is a model assignment. DOI "
        "10.1111/j.1600-079X.2009.00701.x reviews MAO turnover of "
        "kynuramines. Assume MAOA access and dilute trace amine "
        "coefficients 0.01 and 1/(U T) for decarboxylation and "
        "deamination respectively. Buffer water and H+."
    )


amine = cell.stock(cytosol, "5_hydroxykynuramine", U)
carbonyl = cell.stock(cytosol, "deaminated_5_hydroxykynuramine_equivalents", U)
parts: tuple[Component, ...] = (
    HydroxykynurenineDecarboxylation(ddc=active, precursor=product, amine=amine, carbon=gas,
                                     oxidase=resting, flavin_reduced=reduced,
                                     aldehyde=carbonyl, nitrogen=ammonium),
)
start: dict[Stock, Quantity] = {amine: 0 * U, carbonyl: 0 * U}
