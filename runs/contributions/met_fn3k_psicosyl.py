"""FN3K transfers one ATP phosphate to a protein psicosyllysine site.

Assume cytosolic protein access with the FN3K population shared
by ribulosamine repair. Each tagged site retains one lysine, the
hexose adduct and one new phosphate. ADP returns to the exchange
pool. End at the 3-O-phosphorylated ketosamine. The pentose-derived
fragment in l12_fn3k would not conserve carbon here. Leave spontaneous
breakdown and phosphate return unresolved.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c as adp
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l12_fn3k import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion61392(Component):
    source = (
        "RHEA:61392. Q9H479, PMID 14633848. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_61392: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * damaged,
        per_cycle=[move(1, enzyme, bound_61392), spend(1, damaged)],
    )
    release = cycle(
        rate=off * bound_61392,
        per_cycle=[move(1, bound_61392, enzyme), form(1, damaged)],
    )
    convert = cycle(
        rate=turnover * bound_61392 * atp / (half + atp),
        per_cycle=[
            move(1, bound_61392, enzyme),
            spend(1, atp),
            form(1, marked),
            form(1, adp),
        ],
        publish_extent=True,
    )


damaged = cell.stock(cytosol, "psicosyl_lysine_site", U)
marked = cell.stock(cytosol, "phosphopsicosyl_lysine_site", U)
bound_61392 = cell.stock(cytosol, "fn3k_psicosyl_bound_damaged_61392", U)
parts: tuple[Component, ...] = (
    Conversion61392(
        enzyme=enzyme, damaged=damaged, atp=atp,
        marked=marked, adp=adp, bound_61392=bound_61392,
    ).named("met_fn3k_psicosyl_61392"),
    Access(pool=bound_61392, ceiling=4 / T).named("met_fn3k_psicosyl_61392_bound_access"),
)
start: dict[Stock, Quantity] = {
    damaged: 0 * U,
    marked: 0 * U,
    bound_61392: 0 * U,
}
