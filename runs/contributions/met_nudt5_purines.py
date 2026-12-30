"""Nuclear NUDT5 returns deoxynucleoside diphosphates to monophosphates.

Assume rapid exchange of free nucleotides and phosphate through nuclear
pores as for ADP-ribose in l07_nudt5. One phosphate returns per event.
Occupation of the shared Mg dimer limits ADP-ribose use. Cytosolic
kinases can reuse the monophosphates. Keep deoxy and ribo pools apart.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l07_nudt5 import active as enzyme
from runs.contributions.l10_ak1 import damp
from runs.contributions.l10_dck import dgmp
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l10_pyruvate import dgdp
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Conversion64940(Component):
    source = (
        "RHEA:64940. Q9UKK9, PMID 12717453 and 19699693. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    dgdp: Stock = reads_amount(U)
    dgmp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_64940: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * dgdp,
        per_cycle=[move(1, enzyme, bound_64940), spend(1, dgdp)],
    )
    release = cycle(
        rate=off * bound_64940,
        per_cycle=[move(1, bound_64940, enzyme), form(1, dgdp)],
    )
    convert = cycle(
        rate=turnover * bound_64940,
        per_cycle=[
            move(1, bound_64940, enzyme),
            form(1, dgmp),
            form(1, pi),
        ],
        publish_extent=True,
    )


class Conversion64928(Component):
    source = (
        "RHEA:64928. Q9UKK9, PMID 12717453 and 19699693. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    dadp: Stock = reads_amount(U)
    damp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_64928: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * dadp,
        per_cycle=[move(1, enzyme, bound_64928), spend(1, dadp)],
    )
    release = cycle(
        rate=off * bound_64928,
        per_cycle=[move(1, bound_64928, enzyme), form(1, dadp)],
    )
    convert = cycle(
        rate=turnover * bound_64928,
        per_cycle=[
            move(1, bound_64928, enzyme),
            form(1, damp),
            form(1, pi),
        ],
        publish_extent=True,
    )


bound_64940 = cell.stock(nucleus, "nudt5_purines_bound_dgdp_64940", U)
bound_64928 = cell.stock(nucleus, "nudt5_purines_bound_dadp_64928", U)
parts: tuple[Component, ...] = (
    Conversion64940(
        enzyme=enzyme, dgdp=dgdp, dgmp=dgmp,
        pi=pi, bound_64940=bound_64940,
    ).named("met_nudt5_purines_64940"),
    Access(pool=bound_64940, ceiling=4 / T).named("met_nudt5_purines_64940_bound_access"),
    Conversion64928(
        enzyme=enzyme, dadp=dadp, damp=damp,
        pi=pi, bound_64928=bound_64928,
    ).named("met_nudt5_purines_64928"),
    Access(pool=bound_64928, ceiling=4 / T).named("met_nudt5_purines_64928_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_64940: 0 * U,
    bound_64928: 0 * U,
}
