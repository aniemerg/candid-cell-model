"""Cytosolic NUDT14 competes with NUDT5 for ADP-glucose.

Use the optional ADP-glucose stock of l10_adpg. The two phosphorus
atoms leave as AMP and glucose 1-phosphate. The sugar product feeds
phosphoglucomutase. Occupied NUDT14 is unavailable to its UDP-glucose
and ADP-ribose reactions. This route does not consume UDP-glucose
or duplicate its UMP product. Endogenous input remains unresolved.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_nudt14 import active as enzyme
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_adpg import adpg
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion86575(Component):
    source = (
        "RHEA:86575. O95848, PMID 12429023. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    adpg: Stock = reads_amount(U)
    g1p: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    bound_86575: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * adpg,
        per_cycle=[move(1, enzyme, bound_86575), spend(1, adpg)],
    )
    release = cycle(
        rate=off * bound_86575,
        per_cycle=[move(1, bound_86575, enzyme), form(1, adpg)],
    )
    convert = cycle(
        rate=turnover * bound_86575,
        per_cycle=[
            move(1, bound_86575, enzyme),
            form(1, g1p),
            form(1, amp),
        ],
        publish_extent=True,
    )


bound_86575 = cell.stock(cytosol, "nudt14_adpg_bound_adpg_86575", U)
parts: tuple[Component, ...] = (
    Conversion86575(
        enzyme=enzyme, adpg=adpg, g1p=g1p,
        amp=amp, bound_86575=bound_86575,
    ).named("met_nudt14_adpg_86575"),
    Access(pool=bound_86575, ceiling=4 / T).named("met_nudt14_adpg_86575_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_86575: 0 * U,
}
