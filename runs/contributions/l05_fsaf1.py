"""Q8NDD1 FSAF1 (C1orf131). PMID 34516797 identifies a pre-A1
cluster of IMP3, IMP4 and C1orf131 contacted by BMS1 across U3.
Trace an RNA-bound cohort that receives the MPP10 trimer and
FSAF1 before BMS1:RCL1. The sequence of recruitment is assumed.
No direct GTP turnover by FSAF1.

Replace an equal portion of l05_bms1.incomplete with the earlier
sets below. At fixed trimer, pre-rRNA and RCL1 compare BMS1-GTP
use and A1 passage across FSAF1 supply. Count one precursor per
captured and clustered set. Retain one trimer from clustered and
one FSAF1 from BMS1 waiting onward in recycled processomes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount, spend
from runs.contributions import l05_bms1 as b
from runs.contributions.l05_mpp10 import trimer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PreA1Cluster(Component):
    source = "Use BMS1 RNA capture and partner recruitment scales of 2 and 4/(U T)."
    sets: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    clustered: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = cycle(rate=b.route.association * sets * rna,
                    per_cycle=[move(1, sets, captured), spend(1, rna)])
    load = cycle(rate=b.route.recruitment * trimer * captured,
                 per_cycle=[move(1, captured, clustered), spend(1, trimer)])
    finish = cycle(rate=b.route.recruitment * factor * clustered,
                   per_cycle=[move(1, clustered, ready), spend(1, factor)], publish_extent=True)


sets, captured, clustered, factor = (cell.stock(nucleus, name, U) for name in (
    "ssu_without_mpp10_fsaf1_bms1", "ssu_pre_cluster", "ssu_mpp10_waiting_fsaf1", "available_fsaf1",
))
parts: tuple[Component, ...] = (
    PreA1Cluster(sets=sets, rna=b.pre_rrna, captured=captured, trimer=trimer,
                 clustered=clustered, factor=factor, ready=b.waiting),
    Access(pool=trimer).named("mpp10_trimer_access"),
    Access(pool=factor).named("fsaf1_access"),
    synthesis(factor, 0 * U / T, source="Optional FSAF1 nuclear arrival."),
    degradation(factor, 0.05 / T, source="Borrow BMS1 free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sets, captured, clustered, factor)}
