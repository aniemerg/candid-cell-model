"""ASCT1 exchanges D-serine and L-alanine through shared surface sites.

The extracellular D-serine pool can be depleted by entry or
replenished by export. Cytosolic L-alanine is shared with LAT2
and AARS1. Keep this D-serine route separate from L-serine exchange
and from sodium-independent Asc-1. Both orientations bring sodium in.

Use the adjacent bath convention of l06_asct1. Reserve one surface
site with the entering amino acid. Delivery requires the outgoing
amino acid and one external sodium ion, leaving both amino acids
chemically unchanged. Only the inward sodium drive is modeled. Ignore
leak and voltage reversal. Do not borrow a measured L-serine current
midpoint for another ligand. Assume competition with alanine exchange.
Assume one independent 3 U sodium factor for each ion delivered.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_asct1 import active as enzyme
from runs.contributions.l08_grid2 import outside as dser_out
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l10_srr import d_serine as dser_in
from runs.contributions.l11_lat2 import alanine as ala_in
from runs.contributions.l11_lat2 import outside_ala as ala_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion84323(Component):
    source = (
        "RHEA:84323. P43007, PMID 27272177. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    dser_out: Stock = reads_amount(U)
    ala_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    dser_in: Stock = reads_amount(U)
    ala_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_84323: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * dser_out,
        per_cycle=[move(1, enzyme, bound_84323), spend(1, dser_out)],
    )
    release = cycle(
        rate=off * bound_84323,
        per_cycle=[move(1, bound_84323, enzyme), form(1, dser_out)],
    )
    convert = cycle(
        rate=turnover * bound_84323 * ala_in / (half + ala_in) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_84323, enzyme),
            spend(1, ala_in),
            spend(1, na_out),
            form(1, dser_in),
            form(1, ala_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


class Conversion75311(Component):
    source = (
        "RHEA:75311. P43007, PMID 27272177. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ala_out: Stock = reads_amount(U)
    dser_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    ala_in: Stock = reads_amount(U)
    dser_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_75311: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * ala_out,
        per_cycle=[move(1, enzyme, bound_75311), spend(1, ala_out)],
    )
    release = cycle(
        rate=off * bound_75311,
        per_cycle=[move(1, bound_75311, enzyme), form(1, ala_out)],
    )
    convert = cycle(
        rate=turnover * bound_75311 * dser_in / (half + dser_in) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_75311, enzyme),
            spend(1, dser_in),
            spend(1, na_out),
            form(1, ala_in),
            form(1, dser_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


bound_84323 = cell.stock(cytosol, "asct1_alanine_bound_dser_out_84323", U)
bound_75311 = cell.stock(cytosol, "asct1_alanine_bound_ala_out_75311", U)
parts: tuple[Component, ...] = (
    Conversion84323(
        enzyme=enzyme, dser_out=dser_out, ala_in=ala_in,
        na_out=na_out, dser_in=dser_in, ala_out=ala_out, na_in=na_in, bound_84323=bound_84323,
    ).named("met_asct1_alanine_84323"),
    Access(pool=bound_84323, ceiling=4 / T).named("met_asct1_alanine_84323_bound_access"),
    Conversion75311(
        enzyme=enzyme, ala_out=ala_out, dser_in=dser_in,
        na_out=na_out, ala_in=ala_in, dser_out=dser_out, na_in=na_in, bound_75311=bound_75311,
    ).named("met_asct1_alanine_75311"),
    Access(pool=bound_75311, ceiling=4 / T).named("met_asct1_alanine_75311_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_84323: 0 * U,
    bound_75311: 0 * U,
}
