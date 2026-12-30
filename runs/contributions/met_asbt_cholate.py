"""Ileal ASBT can admit free cholate alongside taurocholate.

Keep the luminal free acid separate from the conjugated bile salt
used by CEL. No deconjugation reaction or dietary source is assumed.
The initial uptake approximation borrows a 3 U sodium scale and 1/T
turnover from l08b_asbt. Do not infer a cholate midpoint from
taurocholate. Each entry adds one unconjugated bile acid to the
shared cytosolic pool. Glucuronidation and sulfation are potential
sinks only with compatible expression. No return to the lumen or
transfer between organs is assumed.
Assume one independent 3 U sodium factor for each ion delivered.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ca24g import cholate
from runs.contributions.l08b_asbt import carrier as enzyme
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion71911(Component):
    source = (
        "RHEA:71911. Q12908, PMIDs 9458785 and 9856990. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    cholate: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_71911: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * lumen,
        per_cycle=[move(1, enzyme, bound_71911), spend(1, lumen)],
    )
    release = cycle(
        rate=off * bound_71911,
        per_cycle=[move(1, bound_71911, enzyme), form(1, lumen)],
    )
    convert = cycle(
        rate=turnover * bound_71911 * na_out / (half_na_out + na_out) * na_out / (half_na_out + na_out),
        per_cycle=[
            move(1, bound_71911, enzyme),
            spend(2, na_out),
            form(1, cholate),
            form(2, na_in),
        ],
        publish_extent=True,
    )


lumen = cell.stock(cytosol, "intestinal_lumen_cholate", U)
bound_71911 = cell.stock(cytosol, "outside_asbt_cholate_bound_lumen_71911", U)
parts: tuple[Component, ...] = (
    Conversion71911(
        enzyme=enzyme, lumen=lumen, na_out=na_out,
        cholate=cholate, na_in=na_in, bound_71911=bound_71911,
    ).named("met_asbt_cholate_71911"),
    Access(pool=bound_71911, ceiling=4 / T).named("met_asbt_cholate_71911_bound_access"),
)
start: dict[Stock, Quantity] = {
    lumen: 0 * U,
    bound_71911: 0 * U,
}
