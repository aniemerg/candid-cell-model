"""URAT1 can couple renal urate entry to chloride exit.

Use the adjacent chloride bath as apical fluid for this interval.
The Rhea coefficient n is unresolved. Assume one outgoing chloride
per incoming urate to preserve charge in this comparison. Restrict
the model to initial uptake. Binding can reduce sites available for
orotate and urate exchange against lactate. Free chloride returns to
the same external pool used by chloride-dependent symport. No new
chloride gradient or measured chloride affinity is inferred.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_slc6a14 import chloride_in as cl_in
from runs.contributions.l06_slc6a14 import chloride_out as cl_out
from runs.contributions.l11_urat1 import carrier as enzyme
from runs.contributions.l11_urat1 import urate as urate_in
from runs.contributions.l11_urat1 import urate_o as urate_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion72319(Component):
    source = (
        "RHEA:72319. Q96S37, PMID 12024214. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    urate_out: Stock = reads_amount(U)
    cl_in: Stock = reads_amount(U)
    urate_in: Stock = reads_amount(U)
    cl_out: Stock = reads_amount(U)
    bound_72319: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * urate_out,
        per_cycle=[move(1, enzyme, bound_72319), spend(1, urate_out)],
    )
    release = cycle(
        rate=off * bound_72319,
        per_cycle=[move(1, bound_72319, enzyme), form(1, urate_out)],
    )
    convert = cycle(
        rate=turnover * bound_72319 * cl_in / (half + cl_in),
        per_cycle=[
            move(1, bound_72319, enzyme),
            spend(1, cl_in),
            form(1, urate_in),
            form(1, cl_out),
        ],
        publish_extent=True,
    )


bound_72319 = cell.stock(cytosol, "urat1_chloride_bound_urate_out_72319", U)
parts: tuple[Component, ...] = (
    Conversion72319(
        enzyme=enzyme, urate_out=urate_out, cl_in=cl_in,
        urate_in=urate_in, cl_out=cl_out, bound_72319=bound_72319,
    ).named("met_urat1_chloride_72319"),
    Access(pool=bound_72319, ceiling=4 / T).named("met_urat1_chloride_72319_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_72319: 0 * U,
}
