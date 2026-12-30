"""Matrix NME6 with RCC1L interconverts uridine nucleotides.

The shared matrix UTP pool participates in SLC25A33 exchange. Free
UDP can be supplied by the reverse direction. Keep the ribonucleotide
separate from dUDP. Adenylate and uridylate totals are conserved when
including bound uridylates. Assume symmetric forward and reverse rate
scales under fixed Mg. The ordered two-substrate approximation omits
an explicit phosphohistidine and does not impose a net direction.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_nme6 import active as enzyme
from runs.contributions.l08_pync1 import matrix_utp as utp
from runs.contributions.l10_exchange import adp_m as adp
from runs.contributions.l10_exchange import atp_m as atp
from runs.contributions.met_matrix_udp import udp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion25098(Component):
    source = (
        "RHEA:25098. O75414, PMID 37770567. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_25098: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * udp,
        per_cycle=[move(1, enzyme, bound_25098), spend(1, udp)],
    )
    release = cycle(
        rate=off * bound_25098,
        per_cycle=[move(1, bound_25098, enzyme), form(1, udp)],
    )
    convert = cycle(
        rate=turnover * bound_25098 * atp / (half + atp),
        per_cycle=[
            move(1, bound_25098, enzyme),
            spend(1, atp),
            form(1, utp),
            form(1, adp),
        ],
        publish_extent=True,
    )


class Conversion25098Reverse(Component):
    source = (
        "RHEA:25098. O75414, PMID 37770567. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    bound_25098_back: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * utp,
        per_cycle=[move(1, enzyme, bound_25098_back), spend(1, utp)],
    )
    release = cycle(
        rate=off * bound_25098_back,
        per_cycle=[move(1, bound_25098_back, enzyme), form(1, utp)],
    )
    convert = cycle(
        rate=turnover * bound_25098_back * adp / (half + adp),
        per_cycle=[
            move(1, bound_25098_back, enzyme),
            spend(1, adp),
            form(1, udp),
            form(1, atp),
        ],
        publish_extent=True,
    )


bound_25098 = cell.stock(matrix, "nme6_uridine_bound_udp_25098", U)
bound_25098_back = cell.stock(matrix, "nme6_uridine_bound_utp_25098_back", U)
parts: tuple[Component, ...] = (
    Conversion25098(
        enzyme=enzyme, udp=udp, atp=atp,
        utp=utp, adp=adp, bound_25098=bound_25098,
    ).named("met_nme6_uridine_25098"),
    Access(pool=bound_25098, ceiling=4 / T).named("met_nme6_uridine_25098_bound_access"),
    Conversion25098Reverse(
        enzyme=enzyme, utp=utp, adp=adp,
        udp=udp, atp=atp, bound_25098_back=bound_25098_back,
    ).named("met_nme6_uridine_25098_back"),
    Access(pool=bound_25098_back, ceiling=4 / T).named("met_nme6_uridine_25098_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_25098: 0 * U,
    bound_25098_back: 0 * U,
}
