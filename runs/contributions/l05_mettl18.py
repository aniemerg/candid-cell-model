"""O95568 RHEA:19369. Human RPL3 His245 methylation and slower
Tyr traversal (PMIDs 33693809 and 35674491) motivate an optional
nucleolar pre-60S cohort. Supply in place of additional spare 60S.
Assume equal 1/T export for both states, 1/T methylation at 4 U SAM
and 1 U METTL18. Fold final maturation into export. Keep states
separate through the first Tyr-dependent transfer only.

An optional template cohort allows one new mature 40S and one 60S
to commit. Initiation factors, earlier residues and eEF1A are implicit.
Use 1/T transit at unit recovered Tyr-tRNA, slowed by an illustrative
25% after methylation. Count one Tyr per transfer. The mark remains
on the large subunit after merger into shared pretranslocation 80S."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l05_processome import mature
from runs.contributions.l05_dtd1 import charged, free
from runs.contributions.l06_queuine import ready


class RPL3Methylation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    fast: Stock = reads_amount(U)
    slow: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    write = parameter(0.25 / (U * U * T), nonnegative=True)
    export = parameter(1 / T, nonnegative=True)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(0.75, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    fate = share(bare, capacity=ceiling * bare, grant=proportional)
    recruitment = share(small, capacity=ceiling * small, grant=proportional)
    delivery = share(charged, capacity=ceiling * charged, grant=proportional)
    modify = cycle(rate=write * active * bare * sam,
                   per_cycle=[move(1, bare, marked), move(1, sam, sah)], publish_extent=True)
    direct = flow(source=bare, target=plain, rate=export * bare)
    modified = flow(source=marked, target=methyl, rate=export * marked)
    start_plain = cycle(rate=initiation * small * plain * template,
                        per_cycle=[spend(1, small), move(1, plain, fast)])
    start_methyl = cycle(rate=initiation * small * methyl * template,
                         per_cycle=[spend(1, small), move(1, methyl, slow)])
    decode_plain = cycle(rate=transfer * fast * charged,
                         per_cycle=[move(1, fast, ready), move(1, charged, free)], publish_extent=True)
    decode_methyl = cycle(rate=relative * transfer * slow * charged,
                          per_cycle=[move(1, slow, ready), move(1, charged, free)], publish_extent=True)


active = cell.stock(nucleus, "active_mettl18", U)
bare = cell.stock(nucleus, "rpl3_h245_pre60s", U)
marked = cell.stock(nucleus, "rpl3_h245me_pre60s", U)
plain = cell.stock(cytosol, "rpl3_h245_60s", U)
methyl = cell.stock(cytosol, "rpl3_h245me_60s", U)
template = cell.stock(cytosol, "tyr_sensitive_template", U)
fast = cell.stock(cytosol, "rpl3_h245_tyr_80s", U)
slow = cell.stock(cytosol, "rpl3_h245me_tyr_80s", U)
reaction = RPL3Methylation(
    active=active,
    bare=bare,
    marked=marked,
    plain=plain,
    methyl=methyl,
    template=template,
    fast=fast,
    slow=slow,
    sam=sam,
    sah=sah,
    small=mature,
    charged=charged,
    free=free,
    ready=ready,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    bare: 0 * U,
    marked: 0 * U,
    plain: 0 * U,
    methyl: 0 * U,
    template: 0 * U,
    fast: 0 * U,
    slow: 0 * U,
}
