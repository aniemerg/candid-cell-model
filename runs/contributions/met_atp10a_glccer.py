"""Surface ATP10A flips glucosylceramide into the GLTP-accessible leaflet.

Only delivered ATP10A with CDC50A is eligible. Reserve a mature
heterodimer during binding, in competition with phosphatidylcholine
flipping. ATP10D and ATP10A draw from the same outer leaflet. Release
one inner-leaflet glycolipid with ADP and phosphate per ATP spent.
GLTP can subsequently mobilize it through the existing l08_atp10d
handoff. Access to that protein and extension across acyl species are
assumptions. No direct transfer into Golgi or conversion to ceramide
occurs on this leg.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_atp10a import active as enzyme
from runs.contributions.l08_atp10d import inner
from runs.contributions.l08_atp10d import outer
from runs.contributions.l10_exchange import adp_c as adp
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion66036(Component):
    source = (
        "RHEA:66036. O60312, PMID 30530492. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_66036: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * outer,
        per_cycle=[move(1, enzyme, bound_66036), spend(1, outer)],
    )
    release = cycle(
        rate=off * bound_66036,
        per_cycle=[move(1, bound_66036, enzyme), form(1, outer)],
    )
    convert = cycle(
        rate=turnover * bound_66036 * atp / (half + atp),
        per_cycle=[
            move(1, bound_66036, enzyme),
            spend(1, atp),
            form(1, inner),
            form(1, adp),
            form(1, pi),
        ],
        publish_extent=True,
    )


bound_66036 = cell.stock(cytosol, "atp10a_glccer_bound_outer_66036", U)
parts: tuple[Component, ...] = (
    Conversion66036(
        enzyme=enzyme, outer=outer, atp=atp,
        inner=inner, adp=adp, pi=pi, bound_66036=bound_66036,
    ).named("met_atp10a_glccer_66036"),
    Access(pool=bound_66036, ceiling=4 / T).named("met_atp10a_glccer_66036_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_66036: 0 * U,
}
