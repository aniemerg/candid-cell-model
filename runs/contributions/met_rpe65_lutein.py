"""Membrane RPE65 isomerizes lutein to meso-zeaxanthin.

Use the existing iron-loaded pigment epithelium cohort. The two
xanthophylls are membrane-accessible C40 pools. No palmitate,
retinol or additional cofactor is released on this leg. Binding at
the same enzyme can reduce retinyl ester turnover. That competition
is hypothetical. Borrow its 0.25/T illustrative scale but keep the
carotenoid supply and affinity independent. Restrict the calculation
to initial conversion before intercellular delivery or further loss.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.25/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_rpe65 import rpe65 as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion12729(Component):
    source = (
        "RHEA:12729. Q16518, PMID 28874556. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lutein: Stock = reads_amount(U)
    meso: Stock = reads_amount(U)
    bound_12729: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * lutein,
        per_cycle=[move(1, enzyme, bound_12729), spend(1, lutein)],
    )
    release = cycle(
        rate=off * bound_12729,
        per_cycle=[move(1, bound_12729, enzyme), form(1, lutein)],
    )
    convert = cycle(
        rate=turnover * bound_12729,
        per_cycle=[
            move(1, bound_12729, enzyme),
            form(1, meso),
        ],
        publish_extent=True,
    )


lutein = cell.stock(cytosol, "rpe_membrane_lutein", U)
meso = cell.stock(cytosol, "rpe_membrane_meso_zeaxanthin", U)
bound_12729 = cell.stock(cytosol, "rpe65_lutein_bound_lutein_12729", U)
parts: tuple[Component, ...] = (
    Conversion12729(
        enzyme=enzyme, lutein=lutein, meso=meso,
        bound_12729=bound_12729,
    ).named("met_rpe65_lutein_12729"),
    Access(pool=bound_12729, ceiling=4 / T).named("met_rpe65_lutein_12729_bound_access"),
)
start: dict[Stock, Quantity] = {
    lutein: 0 * U,
    meso: 0 * U,
    bound_12729: 0 * U,
}
