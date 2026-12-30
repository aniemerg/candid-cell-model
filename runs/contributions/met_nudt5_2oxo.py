"""Nuclear NUDT5 removes one phosphate from free 2-oxo-dADP.

Retain one deoxyribose and one 2-oxoadenine on the monophosphate.
Keep 8-oxo and unmodified nucleotide pools separate. Assume rapid
nuclear pore exchange of free phosphate. Occupation of one effective
site per Mg-loaded dimer competes with ADP-ribose hydrolysis and
ATP production. No nucleotide lesion source is inferred.
Assume rapid exchange of the 2-oxo-dAMP product across nuclear pores\nto the cytosolic NUDT1 product inventory.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05b_nudt1_oxo_datp import monophosphate
from runs.contributions.l07_nudt5 import active as enzyme
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Conversion35223(Component):
    source = (
        "RHEA:35223. Q9UKK9, PMID 19699693. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_35223: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * diphosphate,
        per_cycle=[move(1, enzyme, bound_35223), spend(1, diphosphate)],
    )
    release = cycle(
        rate=off * bound_35223,
        per_cycle=[move(1, bound_35223, enzyme), form(1, diphosphate)],
    )
    convert = cycle(
        rate=turnover * bound_35223,
        per_cycle=[
            move(1, bound_35223, enzyme),
            form(1, monophosphate),
            form(1, pi),
        ],
        publish_extent=True,
    )


diphosphate = cell.stock(nucleus, "two_oxo_dadp", U)
bound_35223 = cell.stock(nucleus, "nudt5_2oxo_bound_diphosphate_35223", U)
parts: tuple[Component, ...] = (
    Conversion35223(
        enzyme=enzyme, diphosphate=diphosphate, monophosphate=monophosphate,
        pi=pi, bound_35223=bound_35223,
    ).named("met_nudt5_2oxo_35223"),
    Access(pool=bound_35223, ceiling=4 / T).named("met_nudt5_2oxo_35223_bound_access"),
)
start: dict[Stock, Quantity] = {
    diphosphate: 0 * U,
    bound_35223: 0 * U,
}
