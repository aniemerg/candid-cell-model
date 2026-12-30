"""Apical SIT1 couples pipecolate and sarcosine entry to sodium and chloride.

Use the existing surface sites supplied through collectrin.
The two new bath cohorts compete with proline and glycine. One
transport event removes two sodium ions and one chloride outside
and delivers all three inside. Use an inward initial window with
fixed driving conditions. Keep sarcosine available for mitochondrial
delivery and pipecolate for peroxisomal metabolism only through
their existing cytosolic endpoints. No direct organelle entry.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_crym import pipecolate as pip
from runs.contributions.l06_slc6a14 import chloride_in as cl_in
from runs.contributions.l06_slc6a14 import chloride_out as cl_out
from runs.contributions.l07_sit1 import surface as enzyme
from runs.contributions.l08_gnmt import product as sar
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion71267(Component):
    source = (
        "RHEA:71267. Q9NP91, PMID 15632147. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pip_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    cl_out: Stock = reads_amount(U)
    pip: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    cl_in: Stock = reads_amount(U)
    bound_71267: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * pip_out,
        per_cycle=[move(1, enzyme, bound_71267), spend(1, pip_out)],
    )
    release = cycle(
        rate=off * bound_71267,
        per_cycle=[move(1, bound_71267, enzyme), form(1, pip_out)],
    )
    convert = cycle(
        rate=turnover * bound_71267 * na_out / (half + na_out) * na_out / (half + na_out) * cl_out / (half + cl_out),
        per_cycle=[
            move(1, bound_71267, enzyme),
            spend(2, na_out),
            spend(1, cl_out),
            form(1, pip),
            form(2, na_in),
            form(1, cl_in),
        ],
        publish_extent=True,
    )


class Conversion72227(Component):
    source = (
        "RHEA:72227. Q9NP91, PMID 15632147. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    sar_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    cl_out: Stock = reads_amount(U)
    sar: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    cl_in: Stock = reads_amount(U)
    bound_72227: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * sar_out,
        per_cycle=[move(1, enzyme, bound_72227), spend(1, sar_out)],
    )
    release = cycle(
        rate=off * bound_72227,
        per_cycle=[move(1, bound_72227, enzyme), form(1, sar_out)],
    )
    convert = cycle(
        rate=turnover * bound_72227 * na_out / (half + na_out) * na_out / (half + na_out) * cl_out / (half + cl_out),
        per_cycle=[
            move(1, bound_72227, enzyme),
            spend(2, na_out),
            spend(1, cl_out),
            form(1, sar),
            form(2, na_in),
            form(1, cl_in),
        ],
        publish_extent=True,
    )


pip_out = cell.stock(cytosol, "outside_l_pipecolate", U)
sar_out = cell.stock(cytosol, "outside_sarcosine", U)
bound_71267 = cell.stock(cytosol, "outside_sit1_imino_bound_pip_out_71267", U)
bound_72227 = cell.stock(cytosol, "outside_sit1_imino_bound_sar_out_72227", U)
parts: tuple[Component, ...] = (
    Conversion71267(
        enzyme=enzyme, pip_out=pip_out, na_out=na_out,
        cl_out=cl_out, pip=pip, na_in=na_in, cl_in=cl_in, bound_71267=bound_71267,
    ).named("met_sit1_imino_71267"),
    Access(pool=bound_71267, ceiling=4 / T).named("met_sit1_imino_71267_bound_access"),
    Conversion72227(
        enzyme=enzyme, sar_out=sar_out, na_out=na_out,
        cl_out=cl_out, sar=sar, na_in=na_in, cl_in=cl_in, bound_72227=bound_72227,
    ).named("met_sit1_imino_72227"),
    Access(pool=bound_72227, ceiling=4 / T).named("met_sit1_imino_72227_bound_access"),
)
start: dict[Stock, Quantity] = {
    pip_out: 0 * U,
    sar_out: 0 * U,
    bound_71267: 0 * U,
    bound_72227: 0 * U,
}
