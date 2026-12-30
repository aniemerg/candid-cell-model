"""IYD removes the first iodine from diiodotyrosine before iodide salvage.

Run RHEA:27457 in the reductive direction on cytosol-facing FMN
sites. Binding uses the reduced enzyme. First cleavage returns the
oxidized enzyme and one iodide to the CLN7 pool. Feed the remaining
monoiodotyrosine to l02_iyd for a second, distinct deiodination.
The existing implicit reductase spends one NADPH per reduced FMN.
Both cleavages together cost two reductions and release two iodides.
Assume no direct NADPH binding to IYD. Include the occupied complex
when counting FMN and iodine, with two iodines per bound substrate.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_iyd import client as mono
from runs.contributions.l02_iyd import oxidized
from runs.contributions.l02_iyd import reduced as enzyme
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion27457(Component):
    source = (
        "RHEA:27457. Q6PHW0, PMIDs 15289438, 18434651 and 25395621. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    diiodo: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    iodide: Stock = reads_amount(U)
    bound_27457: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * diiodo,
        per_cycle=[move(1, enzyme, bound_27457), spend(1, diiodo)],
    )
    release = cycle(
        rate=off * bound_27457,
        per_cycle=[move(1, bound_27457, enzyme), form(1, diiodo)],
    )
    convert = cycle(
        rate=turnover * bound_27457,
        per_cycle=[
            move(1, bound_27457, oxidized),
            form(1, mono),
            form(1, iodide),
        ],
        publish_extent=True,
    )


diiodo = cell.stock(cytosol, "diiodotyrosine", U)
bound_27457 = cell.stock(cytosol, "iyd_first_bound_diiodo_27457", U)
parts: tuple[Component, ...] = (
    Conversion27457(
        enzyme=enzyme, diiodo=diiodo, mono=mono,
        iodide=iodide, bound_27457=bound_27457, oxidized=oxidized,
    ).named("met_iyd_first_27457"),
    Access(pool=bound_27457, ceiling=4 / T).named("met_iyd_first_27457_bound_access"),
)
start: dict[Stock, Quantity] = {
    diiodo: 0 * U,
    bound_27457: 0 * U,
}
