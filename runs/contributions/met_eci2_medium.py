"""Peroxisomal ECI2 redirects 3E C8 and C14 esters into hydration.

Retain each acyl-CoA chain and use the common peroxisomal
isomerase from l01_decr2. Keep the 3E species separate from
the 3Z input of l05_eci2. Each 2E product enters the appropriate
chain-resolved HSD17B4 reaction. The C8 ester can reach the C6
NUDT7 pool after thiolysis. The C14 ester can reach the C12 pool
used by ACOT8. The double bond moves without a new dehydrogenation.
No free CoA enters until thiolysis. Assume an early forward interval
with no reverse isomerization or assignment of 3E precursor supply.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_decr2 import isomerase as enzyme
from runs.contributions.l05_px_c8 import intermediates as eight
from runs.contributions.l06_px_lauroyl import intermediates as fourteen
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class Conversion49852(Component):
    source = (
        "RHEA:49852. O75521, PMID 25515061. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    three_eight: Stock = reads_amount(U)
    two_eight: Stock = reads_amount(U)
    bound_49852: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * three_eight,
        per_cycle=[move(1, enzyme, bound_49852), spend(1, three_eight)],
    )
    release = cycle(
        rate=off * bound_49852,
        per_cycle=[move(1, bound_49852, enzyme), form(1, three_eight)],
    )
    convert = cycle(
        rate=turnover * bound_49852,
        per_cycle=[
            move(1, bound_49852, enzyme),
            form(1, two_eight),
        ],
        publish_extent=True,
    )


class Conversion47476(Component):
    source = (
        "RHEA:47476. O75521, PMID 25515061. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    three_fourteen: Stock = reads_amount(U)
    two_fourteen: Stock = reads_amount(U)
    bound_47476: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * three_fourteen,
        per_cycle=[move(1, enzyme, bound_47476), spend(1, three_fourteen)],
    )
    release = cycle(
        rate=off * bound_47476,
        per_cycle=[move(1, bound_47476, enzyme), form(1, three_fourteen)],
    )
    convert = cycle(
        rate=turnover * bound_47476,
        per_cycle=[
            move(1, bound_47476, enzyme),
            form(1, two_fourteen),
        ],
        publish_extent=True,
    )


two_eight = eight[0]
two_fourteen = fourteen[0]
three_eight = cell.stock(peroxisome, "trans3_octenoyl_coa", U)
three_fourteen = cell.stock(peroxisome, "trans3_tetradecenoyl_coa", U)
bound_49852 = cell.stock(peroxisome, "eci2_medium_bound_three_eight_49852", U)
bound_47476 = cell.stock(peroxisome, "eci2_medium_bound_three_fourteen_47476", U)
parts: tuple[Component, ...] = (
    Conversion49852(
        enzyme=enzyme, three_eight=three_eight, two_eight=two_eight,
        bound_49852=bound_49852,
    ).named("met_eci2_medium_49852"),
    Access(pool=bound_49852, ceiling=4 / T).named("met_eci2_medium_49852_bound_access"),
    Conversion47476(
        enzyme=enzyme, three_fourteen=three_fourteen, two_fourteen=two_fourteen,
        bound_47476=bound_47476,
    ).named("met_eci2_medium_47476"),
    Access(pool=bound_47476, ceiling=4 / T).named("met_eci2_medium_47476_bound_access"),
)
start: dict[Stock, Quantity] = {
    three_eight: 0 * U,
    three_fourteen: 0 * U,
    bound_49852: 0 * U,
    bound_47476: 0 * U,
}
