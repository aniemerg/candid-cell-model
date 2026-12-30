"""Apical SLC17A2 can move three sodium ions per phosphate uptake.

Use a conditional phosphate transport mode at fixed membrane
voltage during an inward sodium drive. Follow the external reservoir
convention of NPT1. Occupancy withdraws one external orthophosphate
and successful transport requires all three sodium ions. The sodium
pump can then consume additional ATP. Do not assume an organic anion
flux or a measured ratio to NPT1 turnover.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 50 T mean residence. The 4/T access
limit allows binding alongside turnover at ordinary reference amounts.
Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_plpp3 import phosphate as outside
from runs.contributions.l10_nak import phosphate_c as inside
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion71255(Component):
    source = (
        "RHEA:71255. O00624, GO:0005436 TAS, PMID 9149941. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_71255: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * outside,
        per_cycle=[move(1, enzyme, bound_71255), spend(1, outside)],
    )
    release = cycle(
        rate=off * bound_71255,
        per_cycle=[move(1, bound_71255, enzyme), form(1, outside)],
    )
    convert = cycle(
        rate=turnover * bound_71255 * na_out / (half + na_out) * na_out / (half + na_out) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_71255, enzyme),
            spend(3, na_out),
            form(1, inside),
            form(3, na_in),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "apical_slc17a2", U)
bound_71255 = cell.stock(cytosol, "slc17a2_bound_outside_71255", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_slc17a2_enzyme_access"),
    Conversion71255(
        enzyme=enzyme, outside=outside, na_out=na_out,
        inside=inside, na_in=na_in, bound_71255=bound_71255,
    ).named("met_slc17a2_71255"),
    Access(pool=bound_71255, ceiling=4 / T).named("met_slc17a2_71255_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_71255: 0 * U,
}
