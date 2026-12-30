"""MACROD2 cleaves the alpha anomer of NAD+ to ADP-ribose and nicotinamide.

Assume access to a separate nuclear alpha-NAD+ cohort, without
draining the beta-NAD+ used by sirtuins. One adenine moiety goes
to rapidly exchanging ADP-ribose as in l10_macrod2. The nicotinamide
joins the nuclear SIRT1 product. Competition for active MACROD2 can
limit O-acetyl-ADP-ribose hydrolysis. Do not infer anomerization or
a nuclear source of the alpha substrate.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_adprm import adpr
from runs.contributions.l07_sirt1 import nicotinamide as nam
from runs.contributions.l10_macrod2 import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Conversion68792(Component):
    source = (
        "RHEA:68792. A1Z1Q3, PMID 31599159. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    adpr: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    bound_68792: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * alpha,
        per_cycle=[move(1, enzyme, bound_68792), spend(1, alpha)],
    )
    release = cycle(
        rate=off * bound_68792,
        per_cycle=[move(1, bound_68792, enzyme), form(1, alpha)],
    )
    convert = cycle(
        rate=turnover * bound_68792,
        per_cycle=[
            move(1, bound_68792, enzyme),
            form(1, adpr),
            form(1, nam),
        ],
        publish_extent=True,
    )


alpha = cell.stock(nucleus, "alpha_nad_plus", U)
bound_68792 = cell.stock(nucleus, "macrod2_alpha_nad_bound_alpha_68792", U)
parts: tuple[Component, ...] = (
    Conversion68792(
        enzyme=enzyme, alpha=alpha, adpr=adpr,
        nam=nam, bound_68792=bound_68792,
    ).named("met_macrod2_alpha_nad_68792"),
    Access(pool=bound_68792, ceiling=4 / T).named("met_macrod2_alpha_nad_68792_bound_access"),
)
start: dict[Stock, Quantity] = {
    alpha: 0 * U,
    bound_68792: 0 * U,
}
