"""Human ADH1B oxidizes propan-1-ol and butan-1-ol.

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


class Conversion50704(Component):
    source = (
        "RHEA:50704. P00325, PMIDs 3676282 and 2738060. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate_50704: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    product_50704: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_50704: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * substrate_50704,
        per_cycle=[move(1, enzyme, bound_50704), spend(1, substrate_50704)],
    )
    release = cycle(
        rate=off * bound_50704,
        per_cycle=[move(1, bound_50704, enzyme), form(1, substrate_50704)],
    )
    convert = cycle(
        rate=turnover * bound_50704 * nad / (half + nad),
        per_cycle=[
            move(1, bound_50704, enzyme),
            spend(1, nad),
            form(1, product_50704),
            form(1, nadh),
        ],
        publish_extent=True,
    )


class Conversion33199(Component):
    source = (
        "RHEA:33199. P00325, PMIDs 3676282 and 2738060. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate_33199: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    product_33199: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_33199: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * substrate_33199,
        per_cycle=[move(1, enzyme, bound_33199), spend(1, substrate_33199)],
    )
    release = cycle(
        rate=off * bound_33199,
        per_cycle=[move(1, bound_33199, enzyme), form(1, substrate_33199)],
    )
    convert = cycle(
        rate=turnover * bound_33199 * nad / (half + nad),
        per_cycle=[
            move(1, bound_33199, enzyme),
            spend(1, nad),
            form(1, product_33199),
            form(1, nadh),
        ],
        publish_extent=True,
    )


substrate_50704 = cell.stock(cytosol, "propan_1_ol", U)
product_50704 = cell.stock(cytosol, "propanal", U)
substrate_33199 = cell.stock(cytosol, "butan_1_ol", U)
product_33199 = cell.stock(cytosol, "butanal", U)
bound_50704 = cell.stock(cytosol, "adh1b_short_bound_substrate_50704_50704", U)
bound_33199 = cell.stock(cytosol, "adh1b_short_bound_substrate_33199_33199", U)
parts: tuple[Component, ...] = (
    Conversion50704(
        enzyme=enzyme, substrate_50704=substrate_50704, nad=nad,
        product_50704=product_50704, nadh=nadh, bound_50704=bound_50704,
    ).named("met_adh1b_short_50704"),
    Access(pool=bound_50704, ceiling=4 / T).named("met_adh1b_short_50704_bound_access"),
    Conversion33199(
        enzyme=enzyme, substrate_33199=substrate_33199, nad=nad,
        product_33199=product_33199, nadh=nadh, bound_33199=bound_33199,
    ).named("met_adh1b_short_33199"),
    Access(pool=bound_33199, ceiling=4 / T).named("met_adh1b_short_33199_bound_access"),
)
start: dict[Stock, Quantity] = {
    substrate_50704: 0 * U,
    product_50704: 0 * U,
    substrate_33199: 0 * U,
    product_33199: 0 * U,
    bound_50704: 0 * U,
    bound_33199: 0 * U,
}
