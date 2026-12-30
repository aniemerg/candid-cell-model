"""Two peroxisomal C16 routes converge before the same hydration step.

Use the palmitoyl-CoA produced by C18 shortening in l06_c24_to_c14.
ACOX3 can remove this ester from ACOX1 and ACOT8, occupying a site
otherwise available to branched-chain substrates. On completion one
oxygen becomes one peroxide in the catalase-accessible pool. Assume
immediate bound FAD regeneration. A separate 3E C16 cohort is
conditional. ECI2 shifts its double bond without oxygen consumption.
Both routes preserve one C16 ester and enter the same trans-2 pool,
feeding HSD17B4 and ACAA1. Neither route directly makes acetyl-CoA.
Use an initial forward interval. Do not assign shared rates or
interchangeability to the two distinct proteins.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_decr2 import isomerase
from runs.contributions.l05_catalase import oxygen
from runs.contributions.l05_catalase import peroxide
from runs.contributions.l06_acox3 import active as oxidase
from runs.contributions.l06_c24_to_c14 import chains
from runs.contributions.l06_c24_to_c14 import intermediates as steps
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell


class Conversion40167(Component):
    source = (
        "RHEA:40167. O15254, PMID 29287774. O75521, PMID 25515061. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    oxidase: Stock = reads_amount(U)
    palmitoyl: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    bound_40167: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * oxidase * palmitoyl,
        per_cycle=[move(1, oxidase, bound_40167), spend(1, palmitoyl)],
    )
    release = cycle(
        rate=off * bound_40167,
        per_cycle=[move(1, bound_40167, oxidase), form(1, palmitoyl)],
    )
    convert = cycle(
        rate=turnover * bound_40167 * oxygen / (half + oxygen),
        per_cycle=[
            move(1, bound_40167, oxidase),
            spend(1, oxygen),
            form(1, two),
            form(1, peroxide),
        ],
        publish_extent=True,
    )


class Conversion83231(Component):
    source = (
        "RHEA:83231. O15254, PMID 29287774. O75521, PMID 25515061. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    isomerase: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    bound_83231: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * isomerase * three,
        per_cycle=[move(1, isomerase, bound_83231), spend(1, three)],
    )
    release = cycle(
        rate=off * bound_83231,
        per_cycle=[move(1, bound_83231, isomerase), form(1, three)],
    )
    convert = cycle(
        rate=turnover * bound_83231,
        per_cycle=[
            move(1, bound_83231, isomerase),
            form(1, two),
        ],
        publish_extent=True,
    )


palmitoyl = chains[16]
two = steps[16][0]
three = cell.stock(peroxisome, "trans3_hexadecenoyl_coa", U)
bound_40167 = cell.stock(peroxisome, "acyl_c16_bound_palmitoyl_40167", U)
bound_83231 = cell.stock(peroxisome, "acyl_c16_bound_three_83231", U)
parts: tuple[Component, ...] = (
    Conversion40167(
        oxidase=oxidase, palmitoyl=palmitoyl, oxygen=oxygen,
        two=two, peroxide=peroxide, bound_40167=bound_40167,
    ).named("met_acyl_c16_40167"),
    Access(pool=bound_40167, ceiling=4 / T).named("met_acyl_c16_40167_bound_access"),
    Conversion83231(
        isomerase=isomerase, three=three, two=two,
        bound_83231=bound_83231,
    ).named("met_acyl_c16_83231"),
    Access(pool=bound_83231, ceiling=4 / T).named("met_acyl_c16_83231_bound_access"),
)
start: dict[Stock, Quantity] = {
    three: 0 * U,
    bound_40167: 0 * U,
    bound_83231: 0 * U,
}
