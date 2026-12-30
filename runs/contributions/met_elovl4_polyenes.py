"""ELOVL4 condenses polyunsaturated C30 and C32 esters with malonyl-CoA.

Use the same ER-facing enzyme and malonyl-CoA as the C26 reaction.
The incoming malonyl unit adds two carbons, one CO2 and one free CoA
are released. Each existing cis double bond shifts by two positions
relative to the thioester. Preserve the 3-oxo products as distinct
from the fully processed chains. For example 3-oxo-C32:6 cannot
directly enter the C32:6 condensation. Their supply and downstream
reduction are unresolved.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import malonyl as donor
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l11_elovl4 import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion36851(Component):
    source = (
        "RHEA:36851. Q9GZR5, PMID 23479632. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c305: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    k325: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    bound_36851: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c305,
        per_cycle=[move(1, enzyme, bound_36851), spend(1, c305)],
    )
    release = cycle(
        rate=off * bound_36851,
        per_cycle=[move(1, bound_36851, enzyme), form(1, c305)],
    )
    convert = cycle(
        rate=turnover * bound_36851 * donor / (half + donor),
        per_cycle=[
            move(1, bound_36851, enzyme),
            spend(1, donor),
            form(1, k325),
            form(1, gas),
            form(1, coa),
        ],
        publish_extent=True,
    )


class Conversion36915(Component):
    source = (
        "RHEA:36915. Q9GZR5, PMID 23479632. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c304: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    k324: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    bound_36915: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c304,
        per_cycle=[move(1, enzyme, bound_36915), spend(1, c304)],
    )
    release = cycle(
        rate=off * bound_36915,
        per_cycle=[move(1, bound_36915, enzyme), form(1, c304)],
    )
    convert = cycle(
        rate=turnover * bound_36915 * donor / (half + donor),
        per_cycle=[
            move(1, bound_36915, enzyme),
            spend(1, donor),
            form(1, k324),
            form(1, gas),
            form(1, coa),
        ],
        publish_extent=True,
    )


class Conversion36979(Component):
    source = (
        "RHEA:36979. Q9GZR5, PMID 23479632. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c306: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    k326: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    bound_36979: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c306,
        per_cycle=[move(1, enzyme, bound_36979), spend(1, c306)],
    )
    release = cycle(
        rate=off * bound_36979,
        per_cycle=[move(1, bound_36979, enzyme), form(1, c306)],
    )
    convert = cycle(
        rate=turnover * bound_36979 * donor / (half + donor),
        per_cycle=[
            move(1, bound_36979, enzyme),
            spend(1, donor),
            form(1, k326),
            form(1, gas),
            form(1, coa),
        ],
        publish_extent=True,
    )


class Conversion36983(Component):
    source = (
        "RHEA:36983. Q9GZR5, PMID 23479632. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    c326: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    k346: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    bound_36983: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * c326,
        per_cycle=[move(1, enzyme, bound_36983), spend(1, c326)],
    )
    release = cycle(
        rate=off * bound_36983,
        per_cycle=[move(1, bound_36983, enzyme), form(1, c326)],
    )
    convert = cycle(
        rate=turnover * bound_36983 * donor / (half + donor),
        per_cycle=[
            move(1, bound_36983, enzyme),
            spend(1, donor),
            form(1, k346),
            form(1, gas),
            form(1, coa),
        ],
        publish_extent=True,
    )


c305 = cell.stock(cytosol, "er_c30_5_cis_15_18_21_24_27_coa", U)
k325 = cell.stock(cytosol, "er_3_oxo_c32_5_cis_17_20_23_26_29_coa", U)
c304 = cell.stock(cytosol, "er_c30_4_cis_15_18_21_24_coa", U)
k324 = cell.stock(cytosol, "er_3_oxo_c32_4_cis_17_20_23_26_coa", U)
c306 = cell.stock(cytosol, "er_c30_6_cis_12_15_18_21_24_27_coa", U)
k326 = cell.stock(cytosol, "er_3_oxo_c32_6_cis_14_17_20_23_26_29_coa", U)
c326 = cell.stock(cytosol, "er_c32_6_cis_14_17_20_23_26_29_coa", U)
k346 = cell.stock(cytosol, "er_3_oxo_c34_6_cis_16_19_22_25_28_31_coa", U)
bound_36851 = cell.stock(cytosol, "elovl4_polyenes_bound_c305_36851", U)
bound_36915 = cell.stock(cytosol, "elovl4_polyenes_bound_c304_36915", U)
bound_36979 = cell.stock(cytosol, "elovl4_polyenes_bound_c306_36979", U)
bound_36983 = cell.stock(cytosol, "elovl4_polyenes_bound_c326_36983", U)
parts: tuple[Component, ...] = (
    Conversion36851(
        enzyme=enzyme, c305=c305, donor=donor,
        k325=k325, gas=gas, coa=coa, bound_36851=bound_36851,
    ).named("met_elovl4_polyenes_36851"),
    Access(pool=bound_36851, ceiling=4 / T).named("met_elovl4_polyenes_36851_bound_access"),
    Conversion36915(
        enzyme=enzyme, c304=c304, donor=donor,
        k324=k324, gas=gas, coa=coa, bound_36915=bound_36915,
    ).named("met_elovl4_polyenes_36915"),
    Access(pool=bound_36915, ceiling=4 / T).named("met_elovl4_polyenes_36915_bound_access"),
    Conversion36979(
        enzyme=enzyme, c306=c306, donor=donor,
        k326=k326, gas=gas, coa=coa, bound_36979=bound_36979,
    ).named("met_elovl4_polyenes_36979"),
    Access(pool=bound_36979, ceiling=4 / T).named("met_elovl4_polyenes_36979_bound_access"),
    Conversion36983(
        enzyme=enzyme, c326=c326, donor=donor,
        k346=k346, gas=gas, coa=coa, bound_36983=bound_36983,
    ).named("met_elovl4_polyenes_36983"),
    Access(pool=bound_36983, ceiling=4 / T).named("met_elovl4_polyenes_36983_bound_access"),
)
start: dict[Stock, Quantity] = {
    c305: 0 * U,
    k325: 0 * U,
    c304: 0 * U,
    k324: 0 * U,
    c306: 0 * U,
    k326: 0 * U,
    c326: 0 * U,
    k346: 0 * U,
    bound_36851: 0 * U,
    bound_36915: 0 * U,
    bound_36979: 0 * U,
    bound_36983: 0 * U,
}
