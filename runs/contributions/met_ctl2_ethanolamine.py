"""Surface CTL2 couples ethanolamine uptake to proton exit.

Use the extracellular and cytosolic ethanolamine stocks shared
with CTL1. Assign this flux conditionally to the P2 sites available
for choline uptake. The choline isoform comparison does not resolve
ethanolamine selectivity. Rhea leaves n unresolved. Assume one proton
exits per incoming ethanolamine and no voltage feedback in the initial
window. Retain the choline turnover scale. Free ethanolamine reaches
the existing kinase reaction without an ATP cost in the carrier.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_slc44a1 import etn as etn_out
from runs.contributions.l06_chkb import ethanolamine as etn_in
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_slc44a2 import p2 as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion75467(Component):
    source = (
        "RHEA:75467. Q8IWA5, PMIDs 33789160 and 20665236. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    etn_out: Stock = reads_amount(U)
    h_in: Stock = reads_amount(U)
    etn_in: Stock = reads_amount(U)
    h_out: Stock = reads_amount(U)
    bound_75467: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * etn_out,
        per_cycle=[move(1, enzyme, bound_75467), spend(1, etn_out)],
    )
    release = cycle(
        rate=off * bound_75467,
        per_cycle=[move(1, bound_75467, enzyme), form(1, etn_out)],
    )
    convert = cycle(
        rate=turnover * bound_75467 * h_in / (half + h_in),
        per_cycle=[
            move(1, bound_75467, enzyme),
            spend(1, h_in),
            form(1, etn_in),
            form(1, h_out),
        ],
        publish_extent=True,
    )


bound_75467 = cell.stock(cytosol, "ctl2_ethanolamine_bound_etn_out_75467", U)
parts: tuple[Component, ...] = (
    Conversion75467(
        enzyme=enzyme, etn_out=etn_out, h_in=h_in,
        etn_in=etn_in, h_out=h_out, bound_75467=bound_75467,
    ).named("met_ctl2_ethanolamine_75467"),
    Access(pool=bound_75467, ceiling=4 / T).named("met_ctl2_ethanolamine_75467_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_75467: 0 * U,
}
