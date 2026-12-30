"""Surface MCT9 transports carnitine in addition to creatine.

Use carnitine from BBOX1 on the cytosolic side and the common
SLC22A15 bath outside. Assume comparable accessible volumes and
symmetric encounter scales for a finite gradient, with no direct
ion movement. Only free MCT9 sites can participate in the existing
creatine route. Carnitine export competes with CPT1. Retain separate
creatine and carnitine amounts. Neither the creatine Km values nor
their sodium modifier are transferred to this alternative substrate.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import carnitine as carn_in
from runs.contributions.l08_mct9 import carrier as enzyme
from runs.contributions.l08_slc22a15 import bath as carn_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion34959(Component):
    source = (
        "RHEA:34959. Q7RTY1, PMID 21886157. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    carn_in: Stock = reads_amount(U)
    carn_out: Stock = reads_amount(U)
    bound_34959: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * carn_in,
        per_cycle=[move(1, enzyme, bound_34959), spend(1, carn_in)],
    )
    release = cycle(
        rate=off * bound_34959,
        per_cycle=[move(1, bound_34959, enzyme), form(1, carn_in)],
    )
    convert = cycle(
        rate=turnover * bound_34959,
        per_cycle=[
            move(1, bound_34959, enzyme),
            form(1, carn_out),
        ],
        publish_extent=True,
    )


class Conversion34959Reverse(Component):
    source = (
        "RHEA:34959. Q7RTY1, PMID 21886157. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    carn_out: Stock = reads_amount(U)
    carn_in: Stock = reads_amount(U)
    bound_34959_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * carn_out,
        per_cycle=[move(1, enzyme, bound_34959_back), spend(1, carn_out)],
    )
    release = cycle(
        rate=off * bound_34959_back,
        per_cycle=[move(1, bound_34959_back, enzyme), form(1, carn_out)],
    )
    convert = cycle(
        rate=turnover * bound_34959_back,
        per_cycle=[
            move(1, bound_34959_back, enzyme),
            form(1, carn_in),
        ],
        publish_extent=True,
    )


bound_34959 = cell.stock(cytosol, "mct9_carnitine_bound_carn_in_34959", U)
bound_34959_back = cell.stock(cytosol, "mct9_carnitine_bound_carn_out_34959_back", U)
parts: tuple[Component, ...] = (
    Conversion34959(
        enzyme=enzyme, carn_in=carn_in, carn_out=carn_out,
        bound_34959=bound_34959,
    ).named("met_mct9_carnitine_34959"),
    Access(pool=bound_34959, ceiling=4 / T).named("met_mct9_carnitine_34959_bound_access"),
    Conversion34959Reverse(
        enzyme=enzyme, carn_out=carn_out, carn_in=carn_in,
        bound_34959_back=bound_34959_back,
    ).named("met_mct9_carnitine_34959_back"),
    Access(pool=bound_34959_back, ceiling=4 / T).named("met_mct9_carnitine_34959_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_34959: 0 * U,
    bound_34959_back: 0 * U,
}
