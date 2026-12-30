"""ATP13A4 admits spermidine in competition with putrescine uptake.

Use the mature surface sites in l11_atp13a4 and the same external
spermidine as SLC22A16 and AOC1. Uptake delivers the intact polyamine
to the free intracellular pool used in spermine formation. Charge one
ATP only upon successful transport. Retain the 1 U ATP midpoint and
1/T scale of the putrescine comparison. Assume permissive pH and
ignore the contribution of putrescine transport to membrane voltage.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_slc22a16 import bath as spd_out
from runs.contributions.l10_exchange import adp_c as adp
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l11_atp13a4 import active as enzyme
from runs.contributions.l11_putrescine import spermidine as spd_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion29999(Component):
    source = (
        "RHEA:29999. Q4VNC1, PMID 37371498. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    spd_out: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    spd_in: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_29999: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * spd_out,
        per_cycle=[move(1, enzyme, bound_29999), spend(1, spd_out)],
    )
    release = cycle(
        rate=off * bound_29999,
        per_cycle=[move(1, bound_29999, enzyme), form(1, spd_out)],
    )
    convert = cycle(
        rate=turnover * bound_29999 * atp / (half + atp),
        per_cycle=[
            move(1, bound_29999, enzyme),
            spend(1, atp),
            form(1, spd_in),
            form(1, adp),
            form(1, pi),
        ],
        publish_extent=True,
    )


bound_29999 = cell.stock(cytosol, "atp13a4_spermidine_bound_spd_out_29999", U)
parts: tuple[Component, ...] = (
    Conversion29999(
        enzyme=enzyme, spd_out=spd_out, atp=atp,
        spd_in=spd_in, adp=adp, pi=pi, bound_29999=bound_29999,
    ).named("met_atp13a4_spermidine_29999"),
    Access(pool=bound_29999, ceiling=4 / T).named("met_atp13a4_spermidine_29999_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_29999: 0 * U,
}
