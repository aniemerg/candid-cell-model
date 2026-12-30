"""NUDT4 hydrolyses the 5-diphosphate of 3,5-InsP8, yielding 3-InsP7.

Release one terminal phosphate to the cytosolic orthophosphate
pool. The remaining seven phosphorus atoms include a diphosphate
at position 3. Keep this pair apart from 1,5-InsP8 and 5-InsP7.
Occupancy diverts DIPP2 from 5-InsP7. Borrow the pooled 0.05/T
turnover of l10_nudt4 as an assumption. No positional equilibration
or endogenous supply of this isomer is inferred.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.05/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l10_nudt4 import nudt4 as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion56312(Component):
    source = (
        "RHEA:56312. Q9NZJ9, PMID 10777568. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ip8: Stock = reads_amount(U)
    ip7: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_56312: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.05 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * ip8,
        per_cycle=[move(1, enzyme, bound_56312), spend(1, ip8)],
    )
    release = cycle(
        rate=off * bound_56312,
        per_cycle=[move(1, bound_56312, enzyme), form(1, ip8)],
    )
    convert = cycle(
        rate=turnover * bound_56312,
        per_cycle=[
            move(1, bound_56312, enzyme),
            form(1, ip7),
            form(1, pi),
        ],
        publish_extent=True,
    )


ip8 = cell.stock(cytosol, "three_five_ip8", U)
ip7 = cell.stock(cytosol, "three_ip7", U)
bound_56312 = cell.stock(cytosol, "nudt4_35_ip8_bound_ip8_56312", U)
parts: tuple[Component, ...] = (
    Conversion56312(
        enzyme=enzyme, ip8=ip8, ip7=ip7,
        pi=pi, bound_56312=bound_56312,
    ).named("met_nudt4_35_ip8_56312"),
    Access(pool=bound_56312, ceiling=4 / T).named("met_nudt4_35_ip8_56312_bound_access"),
)
start: dict[Stock, Quantity] = {
    ip8: 0 * U,
    ip7: 0 * U,
    bound_56312: 0 * U,
}
