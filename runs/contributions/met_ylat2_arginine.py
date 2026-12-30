"""Surface y+LAT2 imports glutamine, cysteine or methionine for arginine.

Reserve one assembled SLC7A6 and SLC3A2 heterodimer during loading.
Each inward neutral amino acid requires one sodium and one outgoing
arginine. This yields zero net charge transfer. Use the free methionine
available to MAT2A, the glutamine pool of SNAT1 and reduced cysteine
from CTH. Loss of intracellular arginine competes with ARG1. Assume
an initial sodium drive and borrow the 1.85 U arginine and 3 U sodium
midpoints used for the leucine arm of l08_ylat2.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_elp3 import met as met_in
from runs.contributions.l05_snat1 import glutamine as gln_in
from runs.contributions.l05_snat1 import outside as gln_out
from runs.contributions.l06_arg1 import arginine as arg_in
from runs.contributions.l06_cth import cysteine as cys_in
from runs.contributions.l08_b0at2 import outside_met as met_out
from runs.contributions.l08_cat1 import bath as arg_out
from runs.contributions.l08_lat2_gly import cys_o as cys_out
from runs.contributions.l08_ylat2 import carrier as enzyme
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion70835(Component):
    source = (
        "RHEA:70835. Q92536, PMID 10903140. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    gln_out: Stock = reads_amount(U)
    arg_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    gln_in: Stock = reads_amount(U)
    arg_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_70835: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_arg_in = parameter(1.85 * U, within=(0.001, 1000))
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * gln_out,
        per_cycle=[move(1, enzyme, bound_70835), spend(1, gln_out)],
    )
    release = cycle(
        rate=off * bound_70835,
        per_cycle=[move(1, bound_70835, enzyme), form(1, gln_out)],
    )
    convert = cycle(
        rate=turnover * bound_70835 * arg_in / (half_arg_in + arg_in) * na_out / (half_na_out + na_out),
        per_cycle=[
            move(1, bound_70835, enzyme),
            spend(1, arg_in),
            spend(1, na_out),
            form(1, gln_in),
            form(1, arg_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


class Conversion70847(Component):
    source = (
        "RHEA:70847. Q92536, PMID 10903140. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    cys_out: Stock = reads_amount(U)
    arg_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    cys_in: Stock = reads_amount(U)
    arg_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_70847: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_arg_in = parameter(1.85 * U, within=(0.001, 1000))
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * cys_out,
        per_cycle=[move(1, enzyme, bound_70847), spend(1, cys_out)],
    )
    release = cycle(
        rate=off * bound_70847,
        per_cycle=[move(1, bound_70847, enzyme), form(1, cys_out)],
    )
    convert = cycle(
        rate=turnover * bound_70847 * arg_in / (half_arg_in + arg_in) * na_out / (half_na_out + na_out),
        per_cycle=[
            move(1, bound_70847, enzyme),
            spend(1, arg_in),
            spend(1, na_out),
            form(1, cys_in),
            form(1, arg_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


class Conversion70843(Component):
    source = (
        "RHEA:70843. Q92536, PMID 10903140. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    met_out: Stock = reads_amount(U)
    arg_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    met_in: Stock = reads_amount(U)
    arg_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_70843: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_arg_in = parameter(1.85 * U, within=(0.001, 1000))
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * met_out,
        per_cycle=[move(1, enzyme, bound_70843), spend(1, met_out)],
    )
    release = cycle(
        rate=off * bound_70843,
        per_cycle=[move(1, bound_70843, enzyme), form(1, met_out)],
    )
    convert = cycle(
        rate=turnover * bound_70843 * arg_in / (half_arg_in + arg_in) * na_out / (half_na_out + na_out),
        per_cycle=[
            move(1, bound_70843, enzyme),
            spend(1, arg_in),
            spend(1, na_out),
            form(1, met_in),
            form(1, arg_out),
            form(1, na_in),
        ],
        publish_extent=True,
    )


bound_70835 = cell.stock(cytosol, "ylat2_arginine_bound_gln_out_70835", U)
bound_70847 = cell.stock(cytosol, "ylat2_arginine_bound_cys_out_70847", U)
bound_70843 = cell.stock(cytosol, "ylat2_arginine_bound_met_out_70843", U)
parts: tuple[Component, ...] = (
    Conversion70835(
        enzyme=enzyme, gln_out=gln_out, arg_in=arg_in,
        na_out=na_out, gln_in=gln_in, arg_out=arg_out, na_in=na_in, bound_70835=bound_70835,
    ).named("met_ylat2_arginine_70835"),
    Access(pool=bound_70835, ceiling=4 / T).named("met_ylat2_arginine_70835_bound_access"),
    Conversion70847(
        enzyme=enzyme, cys_out=cys_out, arg_in=arg_in,
        na_out=na_out, cys_in=cys_in, arg_out=arg_out, na_in=na_in, bound_70847=bound_70847,
    ).named("met_ylat2_arginine_70847"),
    Access(pool=bound_70847, ceiling=4 / T).named("met_ylat2_arginine_70847_bound_access"),
    Conversion70843(
        enzyme=enzyme, met_out=met_out, arg_in=arg_in,
        na_out=na_out, met_in=met_in, arg_out=arg_out, na_in=na_in, bound_70843=bound_70843,
    ).named("met_ylat2_arginine_70843"),
    Access(pool=bound_70843, ceiling=4 / T).named("met_ylat2_arginine_70843_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_70835: 0 * U,
    bound_70847: 0 * U,
    bound_70843: 0 * U,
}
