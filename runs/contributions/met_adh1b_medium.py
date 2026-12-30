"""Human ADH1B oxidizes hexan-1-ol and octan-1-ol.

The effective beta1 dimer is shared with retinol oxidation. Assume
one bound substrate per modeled dimer during this minor route. The
aldehyde retains the substrate carbon skeleton and one NAD+ becomes
NADH available to LDH. Use an initial net oxidation approximation.
Hexanal and octanal feed the existing l10_octanal oxidation routes.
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
from runs.contributions.l10_octanal import hexanal as product_60972
from runs.contributions.l10_octanal import substrate as product_24620
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion60972(Component):
    source = (
        "RHEA:60972. P00325, PMID 3676282. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate_60972: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    product_60972: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_60972: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * substrate_60972,
        per_cycle=[move(1, enzyme, bound_60972), spend(1, substrate_60972)],
    )
    release = cycle(
        rate=off * bound_60972,
        per_cycle=[move(1, bound_60972, enzyme), form(1, substrate_60972)],
    )
    convert = cycle(
        rate=turnover * bound_60972 * nad / (half + nad),
        per_cycle=[
            move(1, bound_60972, enzyme),
            spend(1, nad),
            form(1, product_60972),
            form(1, nadh),
        ],
        publish_extent=True,
    )


class Conversion24620(Component):
    source = (
        "RHEA:24620. P00325, PMID 3676282. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate_24620: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    product_24620: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_24620: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * substrate_24620,
        per_cycle=[move(1, enzyme, bound_24620), spend(1, substrate_24620)],
    )
    release = cycle(
        rate=off * bound_24620,
        per_cycle=[move(1, bound_24620, enzyme), form(1, substrate_24620)],
    )
    convert = cycle(
        rate=turnover * bound_24620 * nad / (half + nad),
        per_cycle=[
            move(1, bound_24620, enzyme),
            spend(1, nad),
            form(1, product_24620),
            form(1, nadh),
        ],
        publish_extent=True,
    )


substrate_60972 = cell.stock(cytosol, "hexan_1_ol", U)
substrate_24620 = cell.stock(cytosol, "octan_1_ol", U)
bound_60972 = cell.stock(cytosol, "adh1b_medium_bound_substrate_60972_60972", U)
bound_24620 = cell.stock(cytosol, "adh1b_medium_bound_substrate_24620_24620", U)
parts: tuple[Component, ...] = (
    Conversion60972(
        enzyme=enzyme, substrate_60972=substrate_60972, nad=nad,
        product_60972=product_60972, nadh=nadh, bound_60972=bound_60972,
    ).named("met_adh1b_medium_60972"),
    Access(pool=bound_60972, ceiling=4 / T).named("met_adh1b_medium_60972_bound_access"),
    Conversion24620(
        enzyme=enzyme, substrate_24620=substrate_24620, nad=nad,
        product_24620=product_24620, nadh=nadh, bound_24620=bound_24620,
    ).named("met_adh1b_medium_24620"),
    Access(pool=bound_24620, ceiling=4 / T).named("met_adh1b_medium_24620_bound_access"),
)
start: dict[Stock, Quantity] = {
    substrate_60972: 0 * U,
    substrate_24620: 0 * U,
    bound_60972: 0 * U,
    bound_24620: 0 * U,
}
