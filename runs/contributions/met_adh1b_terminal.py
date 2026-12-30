"""Human ADH1B oxidizes 16-hydroxyhexadecanoate.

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


class Conversion60984(Component):
    source = (
        "RHEA:60984. P00325, PMID 6342669. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate_60984: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    product_60984: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    bound_60984: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * substrate_60984,
        per_cycle=[move(1, enzyme, bound_60984), spend(1, substrate_60984)],
    )
    release = cycle(
        rate=off * bound_60984,
        per_cycle=[move(1, bound_60984, enzyme), form(1, substrate_60984)],
    )
    convert = cycle(
        rate=turnover * bound_60984 * nad / (half + nad),
        per_cycle=[
            move(1, bound_60984, enzyme),
            spend(1, nad),
            form(1, product_60984),
            form(1, nadh),
        ],
        publish_extent=True,
    )


substrate_60984 = cell.stock(cytosol, "omega_hydroxyhexadecanoate", U)
product_60984 = cell.stock(cytosol, "omega_oxohexadecanoate", U)
bound_60984 = cell.stock(cytosol, "adh1b_terminal_bound_substrate_60984_60984", U)
parts: tuple[Component, ...] = (
    Conversion60984(
        enzyme=enzyme, substrate_60984=substrate_60984, nad=nad,
        product_60984=product_60984, nadh=nadh, bound_60984=bound_60984,
    ).named("met_adh1b_terminal_60984"),
    Access(pool=bound_60984, ceiling=4 / T).named("met_adh1b_terminal_60984_bound_access"),
)
start: dict[Stock, Quantity] = {
    substrate_60984: 0 * U,
    product_60984: 0 * U,
    bound_60984: 0 * U,
}
