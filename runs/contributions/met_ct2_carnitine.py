"""CT2 admits carnitine at sites shared with spermidine.

PMID 12089149, apparent carnitine Km 20.3 micromolar. Map to
0.0203 U with the 1 mM/U carnitine convention of l08_slc22a15.
The spermidine-specific 1 micromolar/U bath is separate. Use the
same surface CT2 protein and borrow the 1/T turnover reference.
Assume early uptake under fixed permissive ion conditions. This
adds no explicit sodium cost. Intracellular carnitine supplies
CPT1 and can leave again through other transporters. No acyl
group or CoA is moved here.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 0.5/T, and escape at 0.5
times turnover. Use the assay midpoint (0.0203 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import carnitine as carn_in
from runs.contributions.l08_slc22a15 import bath as carn_out
from runs.contributions.l08_slc22a16 import carrier as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion12089149(Component):
    source = (
        "PMID:12089149. Q86VW1 human CT2 carnitine uptake. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    carn_out: Stock = reads_amount(U)
    carn_in: Stock = reads_amount(U)
    bound_12089149: Stock = reads_amount(U)
    midpoint = parameter(0.0203 * U, within=(0.000001, 1000))
    off = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * carn_out,
        per_cycle=[move(1, enzyme, bound_12089149), spend(1, carn_out)],
    )
    release = cycle(
        rate=off * bound_12089149,
        per_cycle=[move(1, bound_12089149, enzyme), form(1, carn_out)],
    )
    convert = cycle(
        rate=turnover * bound_12089149,
        per_cycle=[
            move(1, bound_12089149, enzyme),
            form(1, carn_in),
        ],
        publish_extent=True,
    )


bound_12089149 = cell.stock(cytosol, "ct2_carnitine_bound_carn_out_12089149", U)
parts: tuple[Component, ...] = (
    Conversion12089149(
        enzyme=enzyme, carn_out=carn_out, carn_in=carn_in,
        bound_12089149=bound_12089149,
    ).named("met_ct2_carnitine_12089149"),
    Access(pool=bound_12089149, ceiling=4 / T).named("met_ct2_carnitine_12089149_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_12089149: 0 * U,
}
