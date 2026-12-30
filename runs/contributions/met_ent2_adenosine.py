"""ENT2 links surface adenosine turnover and intracellular salvage.

PMID 12527552, apparent adenosine Km 75.9 micromolar. Borrow the
1 mM/U adenosine mapping of l08_ent1 to give 0.0759 U. Reuse ENT2,
independent of ENT1. Apply equal transport scales to both sides under
the equal-volume approximation. Outside ADA2 can remove adenosine,
while cytosolic ADK can trap it as AMP. Neither process is implicit
in the transporter. Borrow the 0.05/T ENT2 inosine turnover reference.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 0.025/T, and escape at 1
times turnover. Use the assay midpoint (0.0759 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ent1 import cyt as ado_in
from runs.contributions.l08_ent2 import carrier as enzyme
from runs.contributions.l09_ada2 import adenosine as ado_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion12527552(Component):
    source = (
        "PMID:12527552. Q14542 human ENT2 adenosine uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ado_out: Stock = reads_amount(U)
    ado_in: Stock = reads_amount(U)
    bound_12527552: Stock = reads_amount(U)
    midpoint = parameter(0.0759 * U, within=(0.000001, 1000))
    off = parameter(0.025 / T, nonnegative=True)
    turnover = parameter(0.025 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * ado_out,
        per_cycle=[move(1, enzyme, bound_12527552), spend(1, ado_out)],
    )
    release = cycle(
        rate=off * bound_12527552,
        per_cycle=[move(1, bound_12527552, enzyme), form(1, ado_out)],
    )
    convert = cycle(
        rate=turnover * bound_12527552,
        per_cycle=[
            move(1, bound_12527552, enzyme),
            form(1, ado_in),
        ],
        publish_extent=True,
    )


class Conversion12527552Reverse(Component):
    source = (
        "PMID:12527552. Q14542 human ENT2 adenosine uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ado_in: Stock = reads_amount(U)
    ado_out: Stock = reads_amount(U)
    bound_12527552_back: Stock = reads_amount(U)
    midpoint = parameter(0.0759 * U, within=(0.000001, 1000))
    off = parameter(0.025 / T, nonnegative=True)
    turnover = parameter(0.025 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * ado_in,
        per_cycle=[move(1, enzyme, bound_12527552_back), spend(1, ado_in)],
    )
    release = cycle(
        rate=off * bound_12527552_back,
        per_cycle=[move(1, bound_12527552_back, enzyme), form(1, ado_in)],
    )
    convert = cycle(
        rate=turnover * bound_12527552_back,
        per_cycle=[
            move(1, bound_12527552_back, enzyme),
            form(1, ado_out),
        ],
        publish_extent=True,
    )


bound_12527552 = cell.stock(cytosol, "ent2_adenosine_bound_ado_out_12527552", U)
bound_12527552_back = cell.stock(cytosol, "ent2_adenosine_bound_ado_in_12527552_back", U)
parts: tuple[Component, ...] = (
    Conversion12527552(
        enzyme=enzyme, ado_out=ado_out, ado_in=ado_in,
        bound_12527552=bound_12527552,
    ).named("met_ent2_adenosine_12527552"),
    Access(pool=bound_12527552, ceiling=4 / T).named("met_ent2_adenosine_12527552_bound_access"),
    Conversion12527552Reverse(
        enzyme=enzyme, ado_in=ado_in, ado_out=ado_out,
        bound_12527552_back=bound_12527552_back,
    ).named("met_ent2_adenosine_12527552_back"),
    Access(pool=bound_12527552_back, ceiling=4 / T).named("met_ent2_adenosine_12527552_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_12527552: 0 * U,
    bound_12527552_back: 0 * U,
}
