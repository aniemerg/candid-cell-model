"""Cytosolic PSPH releases D-serine from its O-phosphate ester.

Preserve the alpha carbon configuration and return one phosphate.
The free D-serine joins the serine racemase product. It is separate
from the L-serine used for tRNA charging. Occupancy reduces free PSPH
available to process L-phosphoserine in l10_psph. No endogenous
supply or racemization of phosphoserine is assumed.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l10_psph import psph as enzyme
from runs.contributions.l10_srr import d_serine as serine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion24873(Component):
    source = (
        "RHEA:24873. P78330, PMID 1965857. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_24873: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * ester,
        per_cycle=[move(1, enzyme, bound_24873), spend(1, ester)],
    )
    release = cycle(
        rate=off * bound_24873,
        per_cycle=[move(1, bound_24873, enzyme), form(1, ester)],
    )
    convert = cycle(
        rate=turnover * bound_24873,
        per_cycle=[
            move(1, bound_24873, enzyme),
            form(1, serine),
            form(1, pi),
        ],
        publish_extent=True,
    )


ester = cell.stock(cytosol, "o_phospho_d_serine", U)
bound_24873 = cell.stock(cytosol, "psph_d_serine_bound_ester_24873", U)
parts: tuple[Component, ...] = (
    Conversion24873(
        enzyme=enzyme, ester=ester, serine=serine,
        pi=pi, bound_24873=bound_24873,
    ).named("met_psph_d_serine_24873"),
    Access(pool=bound_24873, ceiling=4 / T).named("met_psph_d_serine_24873_bound_access"),
)
start: dict[Stock, Quantity] = {
    ester: 0 * U,
    bound_24873: 0 * U,
}
