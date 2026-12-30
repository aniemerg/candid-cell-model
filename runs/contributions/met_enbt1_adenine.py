"""Basolateral ENBT1 supplies or releases free adenine alongside guanine.

PMID 26455426, apparent adenine uptake Km 0.94 micromolar.
Assume 100 micromolar/U as for APRT in l10_mtap, hence 0.0094 U,
and matched effective volumes on the two sides. Use this only as
an apparent scale. Whole-cell trapping can bias it downward, since
APRT consumes the intracellular free base explicitly. Occupancy
competes with the guanine route. The 1/T reference is illustrative.
The conditional model connects the existing ENT2 bath to adenine
released from methylthioadenosine without carrying an intact ribose.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 0.5/T, and escape at 0.5
times turnover. Use the assay midpoint (0.0094 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_enbt1 import carrier as enzyme
from runs.contributions.l08_ent2 import adenine_out as base_out
from runs.contributions.l10_mtap import adenine as base_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion26455426(Component):
    source = (
        "PMID:26455426. Q8NBI5 human ENBT1 adenine uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    base_out: Stock = reads_amount(U)
    base_in: Stock = reads_amount(U)
    bound_26455426: Stock = reads_amount(U)
    midpoint = parameter(0.0094 * U, within=(0.000001, 1000))
    off = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * base_out,
        per_cycle=[move(1, enzyme, bound_26455426), spend(1, base_out)],
    )
    release = cycle(
        rate=off * bound_26455426,
        per_cycle=[move(1, bound_26455426, enzyme), form(1, base_out)],
    )
    convert = cycle(
        rate=turnover * bound_26455426,
        per_cycle=[
            move(1, bound_26455426, enzyme),
            form(1, base_in),
        ],
        publish_extent=True,
    )


class Conversion26455426Reverse(Component):
    source = (
        "PMID:26455426. Q8NBI5 human ENBT1 adenine uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    base_in: Stock = reads_amount(U)
    base_out: Stock = reads_amount(U)
    bound_26455426_back: Stock = reads_amount(U)
    midpoint = parameter(0.0094 * U, within=(0.000001, 1000))
    off = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * base_in,
        per_cycle=[move(1, enzyme, bound_26455426_back), spend(1, base_in)],
    )
    release = cycle(
        rate=off * bound_26455426_back,
        per_cycle=[move(1, bound_26455426_back, enzyme), form(1, base_in)],
    )
    convert = cycle(
        rate=turnover * bound_26455426_back,
        per_cycle=[
            move(1, bound_26455426_back, enzyme),
            form(1, base_out),
        ],
        publish_extent=True,
    )


bound_26455426 = cell.stock(cytosol, "enbt1_adenine_bound_base_out_26455426", U)
bound_26455426_back = cell.stock(cytosol, "enbt1_adenine_bound_base_in_26455426_back", U)
parts: tuple[Component, ...] = (
    Conversion26455426(
        enzyme=enzyme, base_out=base_out, base_in=base_in,
        bound_26455426=bound_26455426,
    ).named("met_enbt1_adenine_26455426"),
    Access(pool=bound_26455426, ceiling=4 / T).named("met_enbt1_adenine_26455426_bound_access"),
    Conversion26455426Reverse(
        enzyme=enzyme, base_in=base_in, base_out=base_out,
        bound_26455426_back=bound_26455426_back,
    ).named("met_enbt1_adenine_26455426_back"),
    Access(pool=bound_26455426_back, ceiling=4 / T).named("met_enbt1_adenine_26455426_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_26455426: 0 * U,
    bound_26455426_back: 0 * U,
}
