"""HSD17B14 oxidizes D-arabinose and L-galactose with NAD+.

Only the named stereoisomers participate. L-arabinose and the
ordinary D-galactose pool are distinct. Binding competes with
L-fucose oxidation at the same active enzyme. One sugar becomes
one initial lactone, using one NAD+ and yielding one NADH for the
shared LDH pool. Do not infer sugar supply, lactone hydrolysis or
physiological flux from the human catalytic annotations.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_ldh4 import nadh
from runs.contributions.l10_hsd17b14 import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion81519(Component):
    source = (
        "RHEA:81519. Q9BPX1, PMID 38944119. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    arabinose: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    arabino: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_81519: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * arabinose,
        per_cycle=[move(1, enzyme, bound_81519), spend(1, arabinose)],
    )
    release = cycle(
        rate=off * bound_81519,
        per_cycle=[move(1, bound_81519, enzyme), form(1, arabinose)],
    )
    convert = cycle(
        rate=turnover * bound_81519 * nad / (half + nad),
        per_cycle=[
            move(1, bound_81519, enzyme),
            spend(1, nad),
            form(1, arabino),
            form(1, nadh),
        ],
        publish_extent=True,
    )


class Conversion81523(Component):
    source = (
        "RHEA:81523. Q9BPX1, PMID 38944119. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    galactono: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_81523: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * galactose,
        per_cycle=[move(1, enzyme, bound_81523), spend(1, galactose)],
    )
    release = cycle(
        rate=off * bound_81523,
        per_cycle=[move(1, bound_81523, enzyme), form(1, galactose)],
    )
    convert = cycle(
        rate=turnover * bound_81523 * nad / (half + nad),
        per_cycle=[
            move(1, bound_81523, enzyme),
            spend(1, nad),
            form(1, galactono),
            form(1, nadh),
        ],
        publish_extent=True,
    )


arabinose = cell.stock(cytosol, "d_arabinose", U)
galactose = cell.stock(cytosol, "l_galactose", U)
arabino = cell.stock(cytosol, "d_arabinono_1_5_lactone", U)
galactono = cell.stock(cytosol, "l_galactono_1_5_lactone", U)
bound_81519 = cell.stock(cytosol, "hsd17b14_aldoses_bound_arabinose_81519", U)
bound_81523 = cell.stock(cytosol, "hsd17b14_aldoses_bound_galactose_81523", U)
parts: tuple[Component, ...] = (
    Conversion81519(
        enzyme=enzyme, arabinose=arabinose, nad=nad,
        arabino=arabino, nadh=nadh, bound_81519=bound_81519,
    ).named("met_hsd17b14_aldoses_81519"),
    Access(pool=bound_81519, ceiling=4 / T).named("met_hsd17b14_aldoses_81519_bound_access"),
    Conversion81523(
        enzyme=enzyme, galactose=galactose, nad=nad,
        galactono=galactono, nadh=nadh, bound_81523=bound_81523,
    ).named("met_hsd17b14_aldoses_81523"),
    Access(pool=bound_81523, ceiling=4 / T).named("met_hsd17b14_aldoses_81523_bound_access"),
)
start: dict[Stock, Quantity] = {
    arabinose: 0 * U,
    galactose: 0 * U,
    arabino: 0 * U,
    galactono: 0 * U,
    bound_81519: 0 * U,
    bound_81523: 0 * U,
}
