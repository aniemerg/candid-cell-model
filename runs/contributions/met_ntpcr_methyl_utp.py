"""NTPCR cleaves the terminal phosphate of 5-methyl-UTP.

Assume access to a soluble cytosolic ribonucleotide cohort. Both
nucleotides retain ribose and the methylated base. Only the terminal
phosphate joins the common cytosolic pool. Bound enzyme is unavailable
for ATP and CTP hydrolysis. Borrow the slow 0.05/T turnover from
l10_ntpcr without assigning its ATP or CTP affinity to this substrate.
There is no implied source or conversion to deoxythymidylates.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.05/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l10_ntpcr import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion65580(Component):
    source = (
        "RHEA:65580. Q9BSD7, PMID 17291528. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_65580: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * utp,
        per_cycle=[move(1, enzyme, bound_65580), spend(1, utp)],
    )
    release = cycle(
        rate=off * bound_65580,
        per_cycle=[move(1, bound_65580, enzyme), form(1, utp)],
    )
    convert = cycle(
        rate=turnover * bound_65580,
        per_cycle=[
            move(1, bound_65580, enzyme),
            form(1, udp),
            form(1, pi),
        ],
        publish_extent=True,
    )


utp = cell.stock(cytosol, "five_methyl_utp", U)
udp = cell.stock(cytosol, "five_methyl_udp", U)
bound_65580 = cell.stock(cytosol, "ntpcr_methyl_utp_bound_utp_65580", U)
parts: tuple[Component, ...] = (
    Conversion65580(
        enzyme=enzyme, utp=utp, udp=udp,
        pi=pi, bound_65580=bound_65580,
    ).named("met_ntpcr_methyl_utp_65580"),
    Access(pool=bound_65580, ceiling=4 / T).named("met_ntpcr_methyl_utp_65580_bound_access"),
)
start: dict[Stock, Quantity] = {
    utp: 0 * U,
    udp: 0 * U,
    bound_65580: 0 * U,
}
