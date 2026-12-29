"""O75369, PMC2199218. Select the beta1A-binding FLNB var-1
splice cohort, separate from l01_migfilin's unspecified sites.
Use one accessible integrin contact per FLNB dimer. Compare talin
occupancy and IQSEC1 uptake at matched available beta1A tails.
Both new occupied states retain one receptor and one FLNB dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FilaminTail(Component):
    source = (
        "Assume tail encounter before F-actin engagement, using "
        "1/(U T) association for each step, 1 T tail and 2 T actin "
        "residence borrowed from l01_migfilin. Treat filament as "
        "retained scaffold in excess and bound tails as uptake-protected."
    )
    free: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    partition = share(bound, capacity=limit * bound, grant=proportional)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * free * receptor,
                 per_cycle=[move(1, free, bound), spend(1, receptor)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, free), form(1, receptor)])
    attach = flow(source=bound, target=anchored, rate=on * polymer * bound, publish_total=True)
    detach = flow(source=anchored, target=bound, rate=escape * anchored)


free, bound, anchored = states = tuple(
    cell.stock(cytosol, "flnb_var1_" + name, U) for name in
    ("dimers", "beta1a", "beta1a_anchored")
)
parts: tuple[Component, ...] = (
    FilaminTail(free=free, receptor=tail, bound=bound, polymer=filament, anchored=anchored),
    synthesis(free, 0 * U / T, source="Conditional FLNB var-1 dimer input."),
    degradation(free, 0.05 / T, source="Assume 20 T mean lifetime. Bulk liver hours lack splice resolution."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
