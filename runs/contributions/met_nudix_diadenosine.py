"""Two Nudix cleavage positions partition diadenosine phosphates.

One Ap6A or Ap5A carries two adenosines. Central cleavage feeds
ATP or ATP and ADP, while terminal cleavage feeds AMP plus one
longer mononucleotide. Keep the latter distinct from the similarly
named diadenosine species. All five or six phosphates remain bound.
Both alternatives consume the same substrates and occupy the same
free enzyme pools used in inositol phosphate metabolism. Sources of
the two diadenosine substrates and further p4A and p5A use are open.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import adp_c as adp
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l10_nudt10 import active as dipp3
from runs.contributions.l10_nudt4 import nudt4 as dipp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion32043(Component):
    source = (
        "RHEA:32043. Q9NZJ9 and Q8NFP7, PMIDs 10777568, 12105228 and 12121577. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    dipp2: Stock = reads_amount(U)
    ap6a: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    bound_32043: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * dipp2 * ap6a,
        per_cycle=[move(1, dipp2, bound_32043), spend(1, ap6a)],
    )
    release = cycle(
        rate=off * bound_32043,
        per_cycle=[move(1, bound_32043, dipp2), form(1, ap6a)],
    )
    convert = cycle(
        rate=turnover * bound_32043,
        per_cycle=[
            move(1, bound_32043, dipp2),
            form(2, atp),
        ],
        publish_extent=True,
    )


class Conversion30527(Component):
    source = (
        "RHEA:30527. Q9NZJ9 and Q8NFP7, PMIDs 10777568, 12105228 and 12121577. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    dipp2: Stock = reads_amount(U)
    ap5a: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    bound_30527: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * dipp2 * ap5a,
        per_cycle=[move(1, dipp2, bound_30527), spend(1, ap5a)],
    )
    release = cycle(
        rate=off * bound_30527,
        per_cycle=[move(1, bound_30527, dipp2), form(1, ap5a)],
    )
    convert = cycle(
        rate=turnover * bound_30527,
        per_cycle=[
            move(1, bound_30527, dipp2),
            form(1, adp),
            form(1, atp),
        ],
        publish_extent=True,
    )


class Conversion32047(Component):
    source = (
        "RHEA:32047. Q9NZJ9 and Q8NFP7, PMIDs 10777568, 12105228 and 12121577. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    dipp3: Stock = reads_amount(U)
    ap6a: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    p5a: Stock = reads_amount(U)
    bound_32047: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * dipp3 * ap6a,
        per_cycle=[move(1, dipp3, bound_32047), spend(1, ap6a)],
    )
    release = cycle(
        rate=off * bound_32047,
        per_cycle=[move(1, bound_32047, dipp3), form(1, ap6a)],
    )
    convert = cycle(
        rate=turnover * bound_32047,
        per_cycle=[
            move(1, bound_32047, dipp3),
            form(1, amp),
            form(1, p5a),
        ],
        publish_extent=True,
    )


class Conversion32051(Component):
    source = (
        "RHEA:32051. Q9NZJ9 and Q8NFP7, PMIDs 10777568, 12105228 and 12121577. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    dipp3: Stock = reads_amount(U)
    ap5a: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    p4a: Stock = reads_amount(U)
    bound_32051: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * dipp3 * ap5a,
        per_cycle=[move(1, dipp3, bound_32051), spend(1, ap5a)],
    )
    release = cycle(
        rate=off * bound_32051,
        per_cycle=[move(1, bound_32051, dipp3), form(1, ap5a)],
    )
    convert = cycle(
        rate=turnover * bound_32051,
        per_cycle=[
            move(1, bound_32051, dipp3),
            form(1, amp),
            form(1, p4a),
        ],
        publish_extent=True,
    )


ap5a = cell.stock(cytosol, "diadenosine_pentaphosphate", U)
ap6a = cell.stock(cytosol, "diadenosine_hexaphosphate", U)
p4a = cell.stock(cytosol, "adenosine_5_tetraphosphate", U)
p5a = cell.stock(cytosol, "adenosine_5_pentaphosphate", U)
bound_32043 = cell.stock(cytosol, "nudix_diadenosine_bound_ap6a_32043", U)
bound_30527 = cell.stock(cytosol, "nudix_diadenosine_bound_ap5a_30527", U)
bound_32047 = cell.stock(cytosol, "nudix_diadenosine_bound_ap6a_32047", U)
bound_32051 = cell.stock(cytosol, "nudix_diadenosine_bound_ap5a_32051", U)
parts: tuple[Component, ...] = (
    Conversion32043(
        dipp2=dipp2, ap6a=ap6a, atp=atp,
        bound_32043=bound_32043,
    ).named("met_nudix_diadenosine_32043"),
    Access(pool=bound_32043, ceiling=4 / T).named("met_nudix_diadenosine_32043_bound_access"),
    Conversion30527(
        dipp2=dipp2, ap5a=ap5a, adp=adp,
        atp=atp, bound_30527=bound_30527,
    ).named("met_nudix_diadenosine_30527"),
    Access(pool=bound_30527, ceiling=4 / T).named("met_nudix_diadenosine_30527_bound_access"),
    Conversion32047(
        dipp3=dipp3, ap6a=ap6a, amp=amp,
        p5a=p5a, bound_32047=bound_32047,
    ).named("met_nudix_diadenosine_32047"),
    Access(pool=bound_32047, ceiling=4 / T).named("met_nudix_diadenosine_32047_bound_access"),
    Conversion32051(
        dipp3=dipp3, ap5a=ap5a, amp=amp,
        p4a=p4a, bound_32051=bound_32051,
    ).named("met_nudix_diadenosine_32051"),
    Access(pool=bound_32051, ceiling=4 / T).named("met_nudix_diadenosine_32051_bound_access"),
    Access(pool=ap5a).named("met_nudix_diadenosine_ap5a_access"),
    Access(pool=ap6a).named("met_nudix_diadenosine_ap6a_access"),
)
start: dict[Stock, Quantity] = {
    ap5a: 0 * U,
    ap6a: 0 * U,
    p4a: 0 * U,
    p5a: 0 * U,
    bound_32043: 0 * U,
    bound_30527: 0 * U,
    bound_32047: 0 * U,
    bound_32051: 0 * U,
}
