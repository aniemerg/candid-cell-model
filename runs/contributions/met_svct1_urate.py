"""SVCT1 supports sodium-driven uptake of urate beside reduced ascorbate.

Use the same absorptive aliquot as URAT1 and the active surface
population of l11_svct1. Delivery admits two sodium ions regardless
of the activation curve. This couples urate availability to the
sodium pump independently of chloride exchange. Borrow the 3 U
sodium scale from the ascorbate comparison. Apply only under an
inward sodium drive and omit membrane voltage feedback.
Assume a Hill response of two to sodium with midpoint 3 U.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l11_svct1 import carrier as enzyme
from runs.contributions.l11_urat1 import urate as urate_in
from runs.contributions.l11_urat1 import urate_o as urate_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion76339(Component):
    source = (
        "RHEA:76339. Q9UHI7, PMID 36749388. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    urate_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    urate_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_76339: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * urate_out,
        per_cycle=[move(1, enzyme, bound_76339), spend(1, urate_out)],
    )
    release = cycle(
        rate=off * bound_76339,
        per_cycle=[move(1, bound_76339, enzyme), form(1, urate_out)],
    )
    convert = cycle(
        rate=turnover * bound_76339 * (na_out * na_out) / (half_na_out * half_na_out + na_out * na_out),
        per_cycle=[
            move(1, bound_76339, enzyme),
            spend(2, na_out),
            form(1, urate_in),
            form(2, na_in),
        ],
        publish_extent=True,
    )


bound_76339 = cell.stock(cytosol, "svct1_urate_bound_urate_out_76339", U)
parts: tuple[Component, ...] = (
    Conversion76339(
        enzyme=enzyme, urate_out=urate_out, na_out=na_out,
        urate_in=urate_in, na_in=na_in, bound_76339=bound_76339,
    ).named("met_svct1_urate_76339"),
    Access(pool=bound_76339, ceiling=4 / T).named("met_svct1_urate_76339_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_76339: 0 * U,
}
