"""Peroxisomal HAO2 oxidizes a second hydroxy acid with bound FMN.

The C8 acid competes for free enzyme with 2-hydroxypalmitate and
for O2 with the existing peroxisomal oxidases. Transfer the two
reducing equivalents to one O2, returning FMN to its active state.
The peroxide enters the shared catalase substrate pool. The isolated
hydroxy acid cohort represents accessible substrate only. No entry
route or absolute rate is assigned.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import oxygen
from runs.contributions.l05_catalase import peroxide
from runs.contributions.l12_hao2 import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class Conversion67940(Component):
    source = (
        "RHEA:67940. Q9NYQ3, PMID 10777549. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    bound_67940: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * hydroxy,
        per_cycle=[move(1, enzyme, bound_67940), spend(1, hydroxy)],
    )
    release = cycle(
        rate=off * bound_67940,
        per_cycle=[move(1, bound_67940, enzyme), form(1, hydroxy)],
    )
    convert = cycle(
        rate=turnover * bound_67940 * oxygen / (half + oxygen),
        per_cycle=[
            move(1, bound_67940, enzyme),
            spend(1, oxygen),
            form(1, keto),
            form(1, peroxide),
        ],
        publish_extent=True,
    )


hydroxy = cell.stock(peroxisome, "two_hydroxyoctanoate", U)
keto = cell.stock(peroxisome, "two_oxooctanoate", U)
bound_67940 = cell.stock(peroxisome, "hao2_octanoate_bound_hydroxy_67940", U)
parts: tuple[Component, ...] = (
    Conversion67940(
        enzyme=enzyme, hydroxy=hydroxy, oxygen=oxygen,
        keto=keto, peroxide=peroxide, bound_67940=bound_67940,
    ).named("met_hao2_octanoate_67940"),
    Access(pool=bound_67940, ceiling=4 / T).named("met_hao2_octanoate_67940_bound_access"),
)
start: dict[Stock, Quantity] = {
    hydroxy: 0 * U,
    keto: 0 * U,
    bound_67940: 0 * U,
}
