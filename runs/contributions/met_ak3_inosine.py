"""Matrix AK3 converts AMP to ADP using ITP as a phosphate donor.

Tie AMP from aminoacylation to ADP for oxidative phosphorylation
through the same free AK3 as GTP donation. Model initial transfer
with little IDP. No matrix ITP source is inferred, so this is a
conditional substrate cohort. Do not equate it with cytosolic ITP.
Each event retains the inosine base in IDP and the adenine in ADP.
Omit ATP inhibition for ITP without matched inhibition measurements.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ak3 import active as enzyme
from runs.contributions.l03_rars2 import amp
from runs.contributions.l10_exchange import adp_m as adp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion29867(Component):
    source = (
        "RHEA:29867. Q9UIJ7, PMID 11485571. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    itp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    idp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound_29867: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * itp,
        per_cycle=[move(1, enzyme, bound_29867), spend(1, itp)],
    )
    release = cycle(
        rate=off * bound_29867,
        per_cycle=[move(1, bound_29867, enzyme), form(1, itp)],
    )
    convert = cycle(
        rate=turnover * bound_29867 * amp / (half + amp),
        per_cycle=[
            move(1, bound_29867, enzyme),
            spend(1, amp),
            form(1, idp),
            form(1, adp),
        ],
        publish_extent=True,
    )


itp = cell.stock(matrix, "itp", U)
idp = cell.stock(matrix, "idp", U)
bound_29867 = cell.stock(matrix, "ak3_inosine_bound_itp_29867", U)
parts: tuple[Component, ...] = (
    Conversion29867(
        enzyme=enzyme, itp=itp, amp=amp,
        idp=idp, adp=adp, bound_29867=bound_29867,
    ).named("met_ak3_inosine_29867"),
    Access(pool=bound_29867, ceiling=4 / T).named("met_ak3_inosine_29867_bound_access"),
)
start: dict[Stock, Quantity] = {
    itp: 0 * U,
    idp: 0 * U,
    bound_29867: 0 * U,
}
