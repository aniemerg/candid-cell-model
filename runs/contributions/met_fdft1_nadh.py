"""NADH supports an alternative reductive coupling of two FPP at ER FDFT1.

Bind one C15 starter. Require a second free FPP and one NADH to
complete coupling. Return both diphosphates to the same chain-extension
PPi inventory used by l11_fdft1. One C30 squalene is available to SQLE.
The NAD+ joins cytosolic LDH. Use the same ER face and active FDFT1
sites as the NADPH alternative. Occupancy affects both sterol production
and FPP supply to dolichol assembly. Lump the presqualene intermediate.
Annotation alone does not establish the cellular NADH share.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import fpp
from runs.contributions.l02_dolichol import ppi
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_ldh4 import nadh
from runs.contributions.l11_fdft1 import fdft1 as enzyme
from runs.contributions.l11_fdft1 import squalene
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion32299(Component):
    source = (
        "RHEA:32299. P37268, PMID 10896663. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    fpp: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    squalene: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    bound_32299: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * fpp,
        per_cycle=[move(1, enzyme, bound_32299), spend(1, fpp)],
    )
    release = cycle(
        rate=off * bound_32299,
        per_cycle=[move(1, bound_32299, enzyme), form(1, fpp)],
    )
    convert = cycle(
        rate=turnover * bound_32299 * fpp / (half + fpp) * nadh / (half + nadh),
        per_cycle=[
            move(1, bound_32299, enzyme),
            spend(1, fpp),
            spend(1, nadh),
            form(1, squalene),
            form(2, ppi),
            form(1, nad),
        ],
        publish_extent=True,
    )


bound_32299 = cell.stock(cytosol, "fdft1_nadh_bound_fpp_32299", U)
parts: tuple[Component, ...] = (
    Conversion32299(
        enzyme=enzyme, fpp=fpp, nadh=nadh,
        squalene=squalene, ppi=ppi, nad=nad, bound_32299=bound_32299,
    ).named("met_fdft1_nadh_32299"),
    Access(pool=bound_32299, ceiling=4 / T).named("met_fdft1_nadh_32299_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_32299: 0 * U,
}
