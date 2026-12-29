"""SMYD3 partitions nuclear H4K5 away from JADE1:HBO1.

Q9H7B4 PMID 22419068 Fig 2. Recombinant H4 mass spectrometry
identified K5me1 as the predominant methylated species and cellular
measurements support K5me1. Resolve that first transfer only, omitting
the less abundant higher states and the disputed H3K4 assignment.

At matched 1 U JADE1 complex and limiting nuclear SAM compare 0 and
1 U nuclear SMYD3. K5 methylation removes substrate for acetylation,
leaving more H4 donor for K12 and K16. Free + acetyl + methyl K5
remains 4 U. One SAM becomes one SAH per mark. Buffer protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_h4 import h4k5_free
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class K5Methylation(Component):
    source = "PMID 22419068. Assume dilute encounters on the KMT2A 0.3/(U² T) scale."
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(rate=activity * enzyme * bare * donor,
                  per_cycle=[move(1, bare, marked), move(1, donor, spent)],
                  publish_extent=True)


active = cell.stock(nucleus, "active_nuclear_smyd3", U)
mono = cell.stock(nucleus, "h4k5_me1", U)
start: dict[Stock, Quantity] = {active: 0 * U, mono: 0 * U}
parts: tuple[Component, ...] = (
    K5Methylation(enzyme=active, bare=h4k5_free, marked=mono, donor=sam, spent=sah),
    RemodelerAccess(pool=h4k5_free).named("h4k5_access"),
    pt.synthesis(active, 0 * U / T, source="Optional nuclear SMYD3 cohort."),
    pt.degradation(active, 0.05 / T, source="Borrow KMT2A effective 20 T lifetime."),
)
