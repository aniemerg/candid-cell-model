"""R-HSA-4085350. A regulatory SUMO1 is distinct from the C93 donor.

PMID 18691969 biochemical assays report stronger SP100 modification
through its SUMO-interacting motif and weaker RanGAP1 modification by
K14-modified UBC9. Assume a nuclear pulse of available SP100 and the
nuclear-accessible RanGAP1 fraction. No change to their synthesis.
Track one accepted SUMO1 per substrate. Keep the regulatory mark over
the short pulse. An E2 bearing both modifications carries two SUMO1.
Other E2 clients remain on the conventional branch in this limited model.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_uba2 import e1, loaded
from runs.nuclear_inventory import cell, nucleus


class RegulatorySumo(Component):
    source = (
        "Trans transfer exchanges free acceptor for discharged donor, "
        "so free UBC9 has zero net change but is required. Assume slow "
        "K14 transfer at the PCNA scale. Borrow E1 discharge from l10_uba2."
    )
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    label = parameter(0.1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(
        rate=label * donor * acceptor,
        per_cycle=[move(1, donor, modified)],
        publish_extent=True,
    )
    recharge = cycle(
        rate=transfer * modified * activated,
        per_cycle=[move(1, modified, double), move(1, activated, discharged)],
    )


class ClientSelection(Component):
    source = (
        "Assume equal 1 T transfer times at 1 U conventional donor, "
        "twofold enhancement for SP100 and twofold reduction for RanGAP1 "
        "with K14 SUMO. Only the direction is borrowed from experiment."
    )
    e2: Stock = reads_amount(U)
    regulatory: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    sp: Stock = reads_amount(U)
    marked_sp: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    marked_gap: Stock = reads_amount(U)
    sp_rate = parameter(1 / (U * T), nonnegative=True)
    faster = parameter(2 / (U * T), nonnegative=True)
    slower = parameter(0.5 / (U * T), nonnegative=True)
    prefer_sp = cycle(
        rate=faster * double * sp,
        per_cycle=[move(1, double, regulatory), move(1, sp, marked_sp)],
        publish_extent=True,
    )
    slower_gap = cycle(
        rate=slower * double * gap,
        per_cycle=[move(1, double, regulatory), move(1, gap, marked_gap)],
        publish_extent=True,
    )
    gap_rate = parameter(1 / (U * T), nonnegative=True)
    tag_sp = cycle(
        rate=sp_rate * donor * sp,
        per_cycle=[move(1, donor, e2), move(1, sp, marked_sp)],
        publish_extent=True,
    )
    tag_gap = cycle(
        rate=gap_rate * donor * gap,
        per_cycle=[move(1, donor, e2), move(1, gap, marked_gap)],
        publish_extent=True,
    )


k14 = cell.stock(nucleus, "sumo1_k14_ubc9", U)
both = cell.stock(nucleus, "sumo1_k14_ubc9_sumo1_thioester", U)
sp = cell.stock(nucleus, "sp100", U)
tag_sp = cell.stock(nucleus, "sumo1_sp100", U)
gap = cell.stock(nucleus, "rangap1", U)
tag_gap = cell.stock(nucleus, "sumo1_rangap1", U)
clients = dict(sp=sp, marked_sp=tag_sp, gap=gap, marked_gap=tag_gap)
regulate = RegulatorySumo(
    donor=charged, acceptor=free, modified=k14, double=both, activated=loaded, discharged=e1,
)
selection = ClientSelection(e2=free, donor=charged, regulatory=k14, double=both, **clients)
parts: tuple[Component, ...] = (
    regulate, selection,
    Access(pool=loaded).named("sumo1_e1_access"),
    Access(pool=both).named("k14_thioester_access"),
    Access(pool=sp).named("sp100_access"),
    Access(pool=gap).named("rangap1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (k14, both, sp, tag_sp, gap, tag_gap)}
