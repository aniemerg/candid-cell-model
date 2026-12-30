"""NUDT5 releases one phosphate at a time from soluble 8-oxo nucleotides.

Assume a rapidly exchanging nucleocytosolic pool of free nucleotides
as in l07_nudt5. The first product enters the same 8-oxo-dGDP pool
that NUDT18 and the diphosphate kinase draw from. The monophosphates
join the existing products of diphosphate cleavage. Retain the 8-oxo
moiety throughout. There is no conversion to intact purines here.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05b_nudt18_oxo_dadp import damaged as ad
from runs.contributions.l05b_nudt18_oxo_dadp import monophosphate as am
from runs.contributions.l05b_nudt18_oxo_dgdp import damaged as gd
from runs.contributions.l05b_nudt18_oxo_dgdp import monophosphate as gm
from runs.contributions.l07_nudt5 import active as enzyme
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l11_nudt1 import deoxy as gt
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Conversion59980(Component):
    source = (
        "RHEA:59980. Q9UKK9, PMID 19699693 and 21389046. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    gt: Stock = reads_amount(U)
    gd: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_59980: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * gt,
        per_cycle=[move(1, enzyme, bound_59980), spend(1, gt)],
    )
    release = cycle(
        rate=off * bound_59980,
        per_cycle=[move(1, bound_59980, enzyme), form(1, gt)],
    )
    convert = cycle(
        rate=turnover * bound_59980,
        per_cycle=[
            move(1, bound_59980, enzyme),
            form(1, gd),
            form(1, pi),
        ],
        publish_extent=True,
    )


class Conversion32063(Component):
    source = (
        "RHEA:32063. Q9UKK9, PMID 19699693 and 21389046. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    gd: Stock = reads_amount(U)
    gm: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_32063: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * gd,
        per_cycle=[move(1, enzyme, bound_32063), spend(1, gd)],
    )
    release = cycle(
        rate=off * bound_32063,
        per_cycle=[move(1, bound_32063, enzyme), form(1, gd)],
    )
    convert = cycle(
        rate=turnover * bound_32063,
        per_cycle=[
            move(1, bound_32063, enzyme),
            form(1, gm),
            form(1, pi),
        ],
        publish_extent=True,
    )


class Conversion35219(Component):
    source = (
        "RHEA:35219. Q9UKK9, PMID 19699693 and 21389046. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ad: Stock = reads_amount(U)
    am: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_35219: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * ad,
        per_cycle=[move(1, enzyme, bound_35219), spend(1, ad)],
    )
    release = cycle(
        rate=off * bound_35219,
        per_cycle=[move(1, bound_35219, enzyme), form(1, ad)],
    )
    convert = cycle(
        rate=turnover * bound_35219,
        per_cycle=[
            move(1, bound_35219, enzyme),
            form(1, am),
            form(1, pi),
        ],
        publish_extent=True,
    )


bound_59980 = cell.stock(nucleus, "nudt5_oxo_bound_gt_59980", U)
bound_32063 = cell.stock(nucleus, "nudt5_oxo_bound_gd_32063", U)
bound_35219 = cell.stock(nucleus, "nudt5_oxo_bound_ad_35219", U)
parts: tuple[Component, ...] = (
    Conversion59980(
        enzyme=enzyme, gt=gt, gd=gd,
        pi=pi, bound_59980=bound_59980,
    ).named("met_nudt5_oxo_59980"),
    Access(pool=bound_59980, ceiling=4 / T).named("met_nudt5_oxo_59980_bound_access"),
    Conversion32063(
        enzyme=enzyme, gd=gd, gm=gm,
        pi=pi, bound_32063=bound_32063,
    ).named("met_nudt5_oxo_32063"),
    Access(pool=bound_32063, ceiling=4 / T).named("met_nudt5_oxo_32063_bound_access"),
    Conversion35219(
        enzyme=enzyme, ad=ad, am=am,
        pi=pi, bound_35219=bound_35219,
    ).named("met_nudt5_oxo_35219"),
    Access(pool=bound_35219, ceiling=4 / T).named("met_nudt5_oxo_35219_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_59980: 0 * U,
    bound_32063: 0 * U,
    bound_35219: 0 * U,
}
