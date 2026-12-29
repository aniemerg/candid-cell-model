"""P08708, human processome PMID 34516797. Resolve one uS17 on
the same early RNA body as eS6 (PMC7549620). Use the existing
early body assembly equation for a subset requiring both proteins.
Here the first loaded position is uS17, followed by eS6 and uS12.
Order within this accounting window is assumed. Direct eS6 entry
still represents a distinct cohort with uS17 implicit.

Replace part of eS6's starting set allocation with sets below.
Compare eS6 and uS12 uptake at equal precursor input across uS17
supplies. Count one RNA and one processome per waiting particle,
and one retained uS17 per uS17 load extent through 40S release.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_rps6 as body
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


sets = cell.stock(nucleus, "ssu_sets_requiring_rps17_rps6_rps23", U)
waiting = cell.stock(nucleus, "ssu_waiting_rps17", U)
free = cell.stock(nucleus, "free_nucleolar_rps17", U)
assembly = body.EarlyBodyAssembly(sets=sets, precursor=body.next_step.pre_rrna, waiting=waiting,
                                  free=free, loaded=body.waiting).named("us17_assembly")
parts: tuple[Component, ...] = (
    assembly, Access(pool=free).named("rps17_access"),
    synthesis(free, 0 * U / T, source="Optional uS17 delivery after nuclear import."),
    degradation(free, 0.1 / T, source="Borrow orphan eS6 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sets, waiting, free)}
