"""Q8NG31. PMID 30100357 Fig 4. Approximate S60 phosphorylation
using the human KNL1 fragment phosphomimetic's fivefold weaker PP1
interaction and unchanged microtubule binding. Omit S24/S25 here.
Assume PP1 occupancy precludes the KNL1 engagement route while bound.
This pulse resolves only KMN before engagement, after envelope opening.

At matched KMN vary chromosomal Aurora B. Compare free PPP1CA for
Ska and dynactin return. All three new forms retain one KMN with
dynactin. Marked and occupied-marked each store one extra phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif2c import AuroraMotorMark, chromosomal, atp_c, adp_c
from runs.contributions.l01_knl import kmn, attached, dynactin, capture
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KNL1Contact(Component):
    source = (
        "Transfer Ska PP1 unit encounter and 2 T residence to KNL1. "
        "Apply the affinity ratio entirely to association. Transfer "
        "the Aurora B MCAK rate to exposed S60. Assume rapid buffered "
        "dephosphorylation on engagement, as for NEK2-marked HEC1."
    )
    free: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    held_p: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * free * enzyme, per_cycle=[move(1, free, held), spend(1, enzyme)])
    bind_p = cycle(rate=0.2 * on * phospho * enzyme,
                   per_cycle=[move(1, phospho, held_p), spend(1, enzyme)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, free), form(1, enzyme)])
    leave_p = cycle(rate=off * held_p, per_cycle=[move(1, held_p, phospho), form(1, enzyme)])
    engage = cycle(rate=capture.engagement * phospho,
                   per_cycle=[move(1, phospho, engaged), form(1, motor), form(1, pi)],
                   publish_extent=True)


marked, held, held_p = states = tuple(cell.stock(cytosol, name, U) for name in (
    "kmn_knl1_s60p", "kmn_knl1_ppp1ca", "kmn_knl1_s60p_ppp1ca",
))
parts: tuple[Component, ...] = (
    AuroraMotorMark(kinase=chromosomal, free=kmn, marked=marked,
                    atp=atp_c, adp=adp_c).named("aurora_knl1_s60"),
    Access(pool=marked).named("kmn_knl1_s60_access"),
    KNL1Contact(free=kmn, phospho=marked, enzyme=ppp1ca, held=held, held_p=held_p,
                engaged=attached, motor=dynactin, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
