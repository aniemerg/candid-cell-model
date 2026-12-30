"""ASCT1 exchanges D-serine and L-serine in two sodium-driven orientations.

Share free D-serine with SRR and extracellular D-serine with GRID2.
The L-isomer can enter SHMT1 or seryl-tRNA formation. Two opposite
amino acid trips have zero net serine exchange and admit two sodium
ions. Do not infer racemase activity from an exchange extent.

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
from runs.contributions.l06_asct1 import outside as lser_out
from runs.contributions.l06_asct1 import serine as lser_in
from runs.contributions.l08_grid2 import outside as dser_out
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l10_srr import d_serine as dser_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion84319(Component):
    source = (
        "RHEA:84319. P43007, PMIDs 27272177 and 34630942. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    dser_out: Stock = reads_amount(U)
    lser_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    dser_in: Stock = reads_amount(U)
    lser_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_84319: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * dser_out,
        per_cycle=[move(1, enzyme, bound_84319), spend(1, dser_out)],
    )
    release = cycle(
        rate=off * bound_84319,
        per_cycle=[move(1, bound_84319, enzyme), form(1, dser_out)],
    )
    convert = cycle(
        rate=turnover * bound_84319 * lser_in / (half + lser_in) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_84319, enzyme),
            spend(1, lser_in),
            spend(1, na_out),
            form(1, dser_in),
            form(1, lser_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


class Conversion84363(Component):
    source = (
        "RHEA:84363. P43007, PMIDs 27272177 and 34630942. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lser_out: Stock = reads_amount(U)
    dser_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    lser_in: Stock = reads_amount(U)
    dser_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_84363: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * lser_out,
        per_cycle=[move(1, enzyme, bound_84363), spend(1, lser_out)],
    )
    release = cycle(
        rate=off * bound_84363,
        per_cycle=[move(1, bound_84363, enzyme), form(1, lser_out)],
    )
    convert = cycle(
        rate=turnover * bound_84363 * dser_in / (half + dser_in) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_84363, enzyme),
            spend(1, dser_in),
            spend(1, na_out),
            form(1, lser_in),
            form(1, dser_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


bound_84319 = cell.stock(cytosol, "asct1_serines_bound_dser_out_84319", U)
bound_84363 = cell.stock(cytosol, "asct1_serines_bound_lser_out_84363", U)
parts: tuple[Component, ...] = (
    Conversion84319(
        enzyme=enzyme, dser_out=dser_out, lser_in=lser_in,
        na_out=na_out, dser_in=dser_in, lser_out=lser_out, na_in=na_in, bound_84319=bound_84319,
    ).named("met_asct1_serines_84319"),
    Access(pool=bound_84319, ceiling=4 / T).named("met_asct1_serines_84319_bound_access"),
    Conversion84363(
        enzyme=enzyme, lser_out=lser_out, dser_in=dser_in,
        na_out=na_out, lser_in=lser_in, dser_out=dser_out, na_in=na_in, bound_84363=bound_84363,
    ).named("met_asct1_serines_84363"),
    Access(pool=bound_84363, ceiling=4 / T).named("met_asct1_serines_84363_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_84319: 0 * U,
    bound_84363: 0 * U,
}
