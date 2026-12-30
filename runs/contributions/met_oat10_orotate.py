"""Apical OAT10 can couple orotate recovery to loss of lactate.

PMID 35144162, high-affinity orotate uptake Km 36.3 micromolar
at pH 7.4. Borrow 100 micromolar/U from l11_oat10, giving 0.363 U.
Keep this separate from the urate assay at pH 6.4. A common fixed-pH
comparison and one outgoing lactate per incoming orotate are conditional
extrapolations from the urate route. Borrow its 1 U lactate scale and
1/T turnover reference. Only initial uptake is considered. Use the
same filtered orotate as URAT1. The cytosolic product joins orotate
supplied by pyrimidine biosynthesis.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.25 of
the reference turnover, giving 0.25/T, and escape at 1
times turnover. Use the assay midpoint (0.363 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cad import orotate as oro_in
from runs.contributions.l06_ldh4 import lactate as lac_in
from runs.contributions.l10_mct1 import outside as lac_out
from runs.contributions.l11_oat10 import carrier as enzyme
from runs.contributions.l11_urat1 import orotate_o as oro_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion35144162(Component):
    source = (
        "PMID:35144162. Q9Y226 human OAT10 orotate uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    oro_out: Stock = reads_amount(U)
    lac_in: Stock = reads_amount(U)
    oro_in: Stock = reads_amount(U)
    lac_out: Stock = reads_amount(U)
    bound_35144162: Stock = reads_amount(U)
    midpoint = parameter(0.363 * U, within=(0.000001, 1000))
    off = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * oro_out,
        per_cycle=[move(1, enzyme, bound_35144162), spend(1, oro_out)],
    )
    release = cycle(
        rate=off * bound_35144162,
        per_cycle=[move(1, bound_35144162, enzyme), form(1, oro_out)],
    )
    convert = cycle(
        rate=turnover * bound_35144162 * lac_in / (half + lac_in),
        per_cycle=[
            move(1, bound_35144162, enzyme),
            spend(1, lac_in),
            form(1, oro_in),
            form(1, lac_out),
        ],
        publish_extent=True,
    )


bound_35144162 = cell.stock(cytosol, "oat10_orotate_bound_oro_out_35144162", U)
parts: tuple[Component, ...] = (
    Conversion35144162(
        enzyme=enzyme, oro_out=oro_out, lac_in=lac_in,
        oro_in=oro_in, lac_out=lac_out, bound_35144162=bound_35144162,
    ).named("met_oat10_orotate_35144162"),
    Access(pool=bound_35144162, ceiling=4 / T).named("met_oat10_orotate_35144162_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_35144162: 0 * U,
}
