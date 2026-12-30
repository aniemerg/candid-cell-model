"""Human ADH1B oxidizes 2-methylpropan-1-ol and 3-methylbutan-1-ol.

The effective beta1 dimer is shared with retinol oxidation. Assume
one bound substrate per modeled dimer during this minor route. The
aldehyde retains the substrate carbon skeleton and one NAD+ becomes
NADH available to LDH. Use an initial net oxidation approximation.
Further aldehyde oxidation remains unresolved.
No endogenous alcohol supply or measured tissue flux is inferred.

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
from runs.contributions.l10_adh1b import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion64692(Component):
    source = (
        "RHEA:64692. P00325, PMID 2738060. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate_64692: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    product_64692: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_64692: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * substrate_64692,
        per_cycle=[move(1, enzyme, bound_64692), spend(1, substrate_64692)],
    )
    release = cycle(
        rate=off * bound_64692,
        per_cycle=[move(1, bound_64692, enzyme), form(1, substrate_64692)],
    )
    convert = cycle(
        rate=turnover * bound_64692 * nad / (half + nad),
        per_cycle=[
            move(1, bound_64692, enzyme),
            spend(1, nad),
            form(1, product_64692),
            form(1, nadh),
        ],
        publish_extent=True,
    )


class Conversion18529(Component):
    source = (
        "RHEA:18529. P00325, PMID 2738060. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate_18529: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    product_18529: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_18529: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * substrate_18529,
        per_cycle=[move(1, enzyme, bound_18529), spend(1, substrate_18529)],
    )
    release = cycle(
        rate=off * bound_18529,
        per_cycle=[move(1, bound_18529, enzyme), form(1, substrate_18529)],
    )
    convert = cycle(
        rate=turnover * bound_18529 * nad / (half + nad),
        per_cycle=[
            move(1, bound_18529, enzyme),
            spend(1, nad),
            form(1, product_18529),
            form(1, nadh),
        ],
        publish_extent=True,
    )


substrate_64692 = cell.stock(cytosol, "isobutanol", U)
product_64692 = cell.stock(cytosol, "two_methylpropanal", U)
substrate_18529 = cell.stock(cytosol, "three_methylbutan_1_ol", U)
product_18529 = cell.stock(cytosol, "three_methylbutanal", U)
bound_64692 = cell.stock(cytosol, "adh1b_branched_bound_substrate_64692_64692", U)
bound_18529 = cell.stock(cytosol, "adh1b_branched_bound_substrate_18529_18529", U)
parts: tuple[Component, ...] = (
    Conversion64692(
        enzyme=enzyme, substrate_64692=substrate_64692, nad=nad,
        product_64692=product_64692, nadh=nadh, bound_64692=bound_64692,
    ).named("met_adh1b_branched_64692"),
    Access(pool=bound_64692, ceiling=4 / T).named("met_adh1b_branched_64692_bound_access"),
    Conversion18529(
        enzyme=enzyme, substrate_18529=substrate_18529, nad=nad,
        product_18529=product_18529, nadh=nadh, bound_18529=bound_18529,
    ).named("met_adh1b_branched_18529"),
    Access(pool=bound_18529, ceiling=4 / T).named("met_adh1b_branched_18529_bound_access"),
)
start: dict[Stock, Quantity] = {
    substrate_64692: 0 * U,
    product_64692: 0 * U,
    substrate_18529: 0 * U,
    product_18529: 0 * U,
    bound_64692: 0 * U,
    bound_18529: 0 * U,
}
