"""ENT2 connects surface ART1 nicotinamide release with cytosolic salvage.

Use the ART1 coproduct outside and the shared NNMT substrate
inside. Neither side is nicotinate or nicotinamide riboside. Assume
rapid equilibration of the adjacent fluid and comparable accessible
volumes. An intracellular source can also drive export. Share ENT2
with nucleoside transport and borrow the 0.05/T inosine turnover
scale, without inferring an equal binding affinity or sodium cost.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.05/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_nnmt import nicotinamide as nam_in
from runs.contributions.l08_ent2 import carrier as enzyme
from runs.contributions.l11_art1 import nam as nam_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion86679(Component):
    source = (
        "RHEA:86679. Q14542, PMID 39885119. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    nam_out: Stock = reads_amount(U)
    nam_in: Stock = reads_amount(U)
    bound_86679: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * nam_out,
        per_cycle=[move(1, enzyme, bound_86679), spend(1, nam_out)],
    )
    release = cycle(
        rate=off * bound_86679,
        per_cycle=[move(1, bound_86679, enzyme), form(1, nam_out)],
    )
    convert = cycle(
        rate=turnover * bound_86679,
        per_cycle=[
            move(1, bound_86679, enzyme),
            form(1, nam_in),
        ],
        publish_extent=True,
    )


class Conversion86679Reverse(Component):
    source = (
        "RHEA:86679. Q14542, PMID 39885119. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    nam_in: Stock = reads_amount(U)
    nam_out: Stock = reads_amount(U)
    bound_86679_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * nam_in,
        per_cycle=[move(1, enzyme, bound_86679_back), spend(1, nam_in)],
    )
    release = cycle(
        rate=off * bound_86679_back,
        per_cycle=[move(1, bound_86679_back, enzyme), form(1, nam_in)],
    )
    convert = cycle(
        rate=turnover * bound_86679_back,
        per_cycle=[
            move(1, bound_86679_back, enzyme),
            form(1, nam_out),
        ],
        publish_extent=True,
    )


bound_86679 = cell.stock(cytosol, "ent2_nicotinamide_bound_nam_out_86679", U)
bound_86679_back = cell.stock(cytosol, "ent2_nicotinamide_bound_nam_in_86679_back", U)
parts: tuple[Component, ...] = (
    Conversion86679(
        enzyme=enzyme, nam_out=nam_out, nam_in=nam_in,
        bound_86679=bound_86679,
    ).named("met_ent2_nicotinamide_86679"),
    Access(pool=bound_86679, ceiling=4 / T).named("met_ent2_nicotinamide_86679_bound_access"),
    Conversion86679Reverse(
        enzyme=enzyme, nam_in=nam_in, nam_out=nam_out,
        bound_86679_back=bound_86679_back,
    ).named("met_ent2_nicotinamide_86679_back"),
    Access(pool=bound_86679_back, ceiling=4 / T).named("met_ent2_nicotinamide_86679_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_86679: 0 * U,
    bound_86679_back: 0 * U,
}
