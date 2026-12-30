"""Apical PAT1 admits one D-serine with one proton.

Use the D-serine bath shared by Asc-1 and GRID2 as the apical
exposure in this comparison. Hold the proton drive inward and
count one exchangeable proton transferred from bath to cytosol.
Keep the lysosomal PAT1 pool and L-serine separate. A PAT1 site
bound here cannot contribute to proline or beta-alanine uptake.
No substrate supply from cellular racemization is imposed here.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_grid2 import outside as ds_out
from runs.contributions.l08_pat1_beta import carrier as enzyme
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_srr import d_serine as ds_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion70647(Component):
    source = (
        "RHEA:70647. Q7Z2H8, PMID 12527723. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ds_out: Stock = reads_amount(U)
    h_out: Stock = reads_amount(U)
    ds_in: Stock = reads_amount(U)
    h_in: Stock = reads_amount(U)
    bound_70647: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * ds_out,
        per_cycle=[move(1, enzyme, bound_70647), spend(1, ds_out)],
    )
    release = cycle(
        rate=off * bound_70647,
        per_cycle=[move(1, bound_70647, enzyme), form(1, ds_out)],
    )
    convert = cycle(
        rate=turnover * bound_70647 * h_out / (half + h_out),
        per_cycle=[
            move(1, bound_70647, enzyme),
            spend(1, h_out),
            form(1, ds_in),
            form(1, h_in),
        ],
        publish_extent=True,
    )


bound_70647 = cell.stock(cytosol, "pat1_d_serine_bound_ds_out_70647", U)
parts: tuple[Component, ...] = (
    Conversion70647(
        enzyme=enzyme, ds_out=ds_out, h_out=h_out,
        ds_in=ds_in, h_in=h_in, bound_70647=bound_70647,
    ).named("met_pat1_d_serine_70647"),
    Access(pool=bound_70647, ceiling=4 / T).named("met_pat1_d_serine_70647_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_70647: 0 * U,
}
