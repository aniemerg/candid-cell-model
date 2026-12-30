"""ASCT1 links L-serine and L-alanine transport to asparagine and proline.

Incoming serine can withdraw asparagine from NARS1 or proline
from EPRS1. Incoming asparagine can replenish that pool by exporting
alanine. Keep the proline distinct from hydroxyproline and use the
existing neutral amino acid bath. No additional return arms are assumed.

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
from runs.contributions.l01_aspg import asn as asn_in
from runs.contributions.l06_asct1 import active as enzyme
from runs.contributions.l06_asct1 import outside as lser_out
from runs.contributions.l06_asct1 import serine as lser_in
from runs.contributions.l06_pat1 import free as pro_in
from runs.contributions.l08_atb_histidine import asn_out
from runs.contributions.l08_prot import bath as pro_out
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l11_lat2 import alanine as ala_in
from runs.contributions.l11_lat2 import outside_ala as ala_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion84367(Component):
    source = (
        "RHEA:84367. P43007, PMIDs 34630942 and 8910405. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lser_out: Stock = reads_amount(U)
    asn_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    lser_in: Stock = reads_amount(U)
    asn_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_84367: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * lser_out,
        per_cycle=[move(1, enzyme, bound_84367), spend(1, lser_out)],
    )
    release = cycle(
        rate=off * bound_84367,
        per_cycle=[move(1, bound_84367, enzyme), form(1, lser_out)],
    )
    convert = cycle(
        rate=turnover * bound_84367 * asn_in / (half + asn_in) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_84367, enzyme),
            spend(1, asn_in),
            spend(1, na_out),
            form(1, lser_in),
            form(1, asn_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


class Conversion84371(Component):
    source = (
        "RHEA:84371. P43007, PMIDs 34630942 and 8910405. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lser_out: Stock = reads_amount(U)
    pro_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    lser_in: Stock = reads_amount(U)
    pro_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_84371: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * lser_out,
        per_cycle=[move(1, enzyme, bound_84371), spend(1, lser_out)],
    )
    release = cycle(
        rate=off * bound_84371,
        per_cycle=[move(1, bound_84371, enzyme), form(1, lser_out)],
    )
    convert = cycle(
        rate=turnover * bound_84371 * pro_in / (half + pro_in) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_84371, enzyme),
            spend(1, pro_in),
            spend(1, na_out),
            form(1, lser_in),
            form(1, pro_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


class Conversion84355(Component):
    source = (
        "RHEA:84355. P43007, PMIDs 34630942 and 8910405. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    asn_out: Stock = reads_amount(U)
    ala_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    asn_in: Stock = reads_amount(U)
    ala_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_84355: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * asn_out,
        per_cycle=[move(1, enzyme, bound_84355), spend(1, asn_out)],
    )
    release = cycle(
        rate=off * bound_84355,
        per_cycle=[move(1, bound_84355, enzyme), form(1, asn_out)],
    )
    convert = cycle(
        rate=turnover * bound_84355 * ala_in / (half + ala_in) * na_out / (half + na_out),
        per_cycle=[
            move(1, bound_84355, enzyme),
            spend(1, ala_in),
            spend(1, na_out),
            form(1, asn_in),
            form(1, ala_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


bound_84367 = cell.stock(cytosol, "asct1_asparagine_bound_lser_out_84367", U)
bound_84371 = cell.stock(cytosol, "asct1_asparagine_bound_lser_out_84371", U)
bound_84355 = cell.stock(cytosol, "asct1_asparagine_bound_asn_out_84355", U)
parts: tuple[Component, ...] = (
    Conversion84367(
        enzyme=enzyme, lser_out=lser_out, asn_in=asn_in,
        na_out=na_out, lser_in=lser_in, asn_out=asn_out, na_in=na_in, bound_84367=bound_84367,
    ).named("met_asct1_asparagine_84367"),
    Access(pool=bound_84367, ceiling=4 / T).named("met_asct1_asparagine_84367_bound_access"),
    Conversion84371(
        enzyme=enzyme, lser_out=lser_out, pro_in=pro_in,
        na_out=na_out, lser_in=lser_in, pro_out=pro_out, na_in=na_in, bound_84371=bound_84371,
    ).named("met_asct1_asparagine_84371"),
    Access(pool=bound_84371, ceiling=4 / T).named("met_asct1_asparagine_84371_bound_access"),
    Conversion84355(
        enzyme=enzyme, asn_out=asn_out, ala_in=ala_in,
        na_out=na_out, asn_in=asn_in, ala_out=ala_out, na_in=na_in, bound_84355=bound_84355,
    ).named("met_asct1_asparagine_84355"),
    Access(pool=bound_84355, ceiling=4 / T).named("met_asct1_asparagine_84355_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_84367: 0 * U,
    bound_84371: 0 * U,
    bound_84355: 0 * U,
}
