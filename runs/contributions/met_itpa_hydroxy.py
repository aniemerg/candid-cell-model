"""ITPA releases pyrophosphate while retaining the N6-hydroxy-dAMP moiety.

One modified deoxynucleotide remains intact down to the alpha
phosphate. Both other phosphates enter the common cytosolic PPi pool
before any further hydrolysis. Occupancy competes with ITP and dITP
processing. No inosine affinity is transferred to this substrate.
Separate the product from dAMP used by adenylate kinase.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_itpa import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion83971(Component):
    source = (
        "RHEA:83971. Q9BY32, PMID 17090528. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    bound_83971: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * triphosphate,
        per_cycle=[move(1, enzyme, bound_83971), spend(1, triphosphate)],
    )
    release = cycle(
        rate=off * bound_83971,
        per_cycle=[move(1, bound_83971, enzyme), form(1, triphosphate)],
    )
    convert = cycle(
        rate=turnover * bound_83971,
        per_cycle=[
            move(1, bound_83971, enzyme),
            form(1, monophosphate),
            form(1, ppi),
        ],
        publish_extent=True,
    )


triphosphate = cell.stock(cytosol, "n6_hydroxy_datp", U)
monophosphate = cell.stock(cytosol, "n6_hydroxy_damp", U)
bound_83971 = cell.stock(cytosol, "itpa_hydroxy_bound_triphosphate_83971", U)
parts: tuple[Component, ...] = (
    Conversion83971(
        enzyme=enzyme, triphosphate=triphosphate, monophosphate=monophosphate,
        ppi=ppi, bound_83971=bound_83971,
    ).named("met_itpa_hydroxy_83971"),
    Access(pool=bound_83971, ceiling=4 / T).named("met_itpa_hydroxy_83971_bound_access"),
)
start: dict[Stock, Quantity] = {
    triphosphate: 0 * U,
    monophosphate: 0 * U,
    bound_83971: 0 * U,
}
