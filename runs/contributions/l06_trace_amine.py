"""Compare serotonin clearance at equal incoming indole amino acid
and oxygen. Count tryptophan nitrogen transferred into ammonium on
deamination and the carbon lost as CO2 on decarboxylation. Only
l10_maoa reoxidizes reduced enzyme and releases peroxide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_wars1 import trp
from runs.contributions.l09_ddc import active, gas
from runs.contributions.l10_maoa import resting, reduced, ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TraceAmineTurnover(Component):
    source = (
        "Human-GEM MAR06707 P20711 RHEA:30340. Assume minor DDC "
        "activity at 1% of the dilute 5-HTP coefficient to represent "
        "trace flux, not measured specificity. PMID 12538805 recombinant "
        "human MAO-A forms indole-3-acetaldehyde. Borrow serotonin "
        "half-reaction coefficient. Buffer water and protons."
    )
    ddc: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    flavin_reduced: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    decarboxylation = parameter(0.01/(U*T), nonnegative=True)
    oxidation = parameter(1/(U*T), nonnegative=True)
    release = cycle(rate=decarboxylation * ddc * precursor,
                    per_cycle=[move(1, precursor, amine), form(1, carbon)])
    turnover = cycle(rate=oxidation * oxidase * amine,
                     per_cycle=[move(1, oxidase, flavin_reduced), move(1, amine, aldehyde),
                                form(1, nitrogen)], publish_extent=True)


amine = cell.stock(cytosol, "tryptamine", U)
aldehyde = cell.stock(cytosol, "indole_3_acetaldehyde", U)
parts: tuple[Component, ...] = (
    TraceAmineTurnover(ddc=active, precursor=trp, amine=amine, carbon=gas,
                       oxidase=resting, flavin_reduced=reduced, aldehyde=aldehyde, nitrogen=ammonium),
)
start: dict[Stock, Quantity] = {amine: 0 * U, aldehyde: 0 * U}
