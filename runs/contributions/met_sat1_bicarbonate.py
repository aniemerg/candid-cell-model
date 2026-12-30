"""Basolateral SAT1 transports two bicarbonates for one sulfate.

Treat the external bicarbonate stock as the interstitial
aliquot here. Keep sulfate separate from the apical NaS1 bath.
Forward occupancy retains the first bicarbonate and successful
passage requires a second bicarbonate and intracellular sulfate.
Reverse occupancy retains a sulfate until two internal bicarbonates
are available. This conserves carbon, sulfur and charge. Use the
chloride-dependent proton inhibition from l08_sat1 as a nonconsuming
gate, with an assumed 1 U chloride midpoint and proton midpoints
of 0.1 and 10 U. Borrow its 0.1/T turnover. Hold voltage fixed.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_slc4a7 import outside as bo
from runs.contributions.l06_slc6a14 import chloride_out as chloride
from runs.contributions.l08_sat1 import active as enzyme
from runs.contributions.l08_sat1 import sulfate as so
from runs.contributions.l08_slc13a1 import inside as si
from runs.contributions.l10_mct1 import h_out as protons
from runs.contributions.l11_aqp6 import bicarbonate as bi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion72387(Component):
    source = (
        "RHEA:72387. Q9H2B4, PMID 27125215. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bound_72387: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    turnover = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * bo * ((1 * U / (1 + protons / (0.1 * U)) + chloride / (1 + protons / (10 * U))) / (1 * U + chloride)),
        per_cycle=[move(1, enzyme, bound_72387), spend(1, bo)],
    )
    release = cycle(
        rate=off * bound_72387,
        per_cycle=[move(1, bound_72387, enzyme), form(1, bo)],
    )
    convert = cycle(
        rate=turnover * bound_72387 * bo / (half + bo) * si / (half + si),
        per_cycle=[
            move(1, bound_72387, enzyme),
            spend(1, bo),
            spend(1, si),
            form(1, so),
            form(2, bi),
        ],
        publish_extent=True,
    )


class Conversion72387Reverse(Component):
    source = (
        "RHEA:72387. Q9H2B4, PMID 27125215. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    bound_72387_back: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    turnover = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * so * ((1 * U / (1 + protons / (0.1 * U)) + chloride / (1 + protons / (10 * U))) / (1 * U + chloride)),
        per_cycle=[move(1, enzyme, bound_72387_back), spend(1, so)],
    )
    release = cycle(
        rate=off * bound_72387_back,
        per_cycle=[move(1, bound_72387_back, enzyme), form(1, so)],
    )
    convert = cycle(
        rate=turnover * bound_72387_back * bi / (half + bi) * bi / (half + bi),
        per_cycle=[
            move(1, bound_72387_back, enzyme),
            spend(2, bi),
            form(2, bo),
            form(1, si),
        ],
        publish_extent=True,
    )


bound_72387 = cell.stock(cytosol, "sat1_bicarbonate_bound_bo_72387", U)
bound_72387_back = cell.stock(cytosol, "sat1_bicarbonate_bound_so_72387_back", U)
parts: tuple[Component, ...] = (
    Conversion72387(
        enzyme=enzyme, bo=bo, si=si,
        so=so, bi=bi, bound_72387=bound_72387, chloride=chloride, protons=protons,
    ).named("met_sat1_bicarbonate_72387"),
    Access(pool=bound_72387, ceiling=4 / T).named("met_sat1_bicarbonate_72387_bound_access"),
    Conversion72387Reverse(
        enzyme=enzyme, so=so, bi=bi,
        bo=bo, si=si, bound_72387_back=bound_72387_back, chloride=chloride, protons=protons,
    ).named("met_sat1_bicarbonate_72387_back"),
    Access(pool=bound_72387_back, ceiling=4 / T).named("met_sat1_bicarbonate_72387_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_72387: 0 * U,
    bound_72387_back: 0 * U,
}
