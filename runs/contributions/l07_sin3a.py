"""Optional ES-like retention of a FAM60A-containing SIN3A cohort.

CPX-3323 (ECO:0005547) leaves subunit counts unresolved. PMID 28554894
reports Fam60a-dependent retention of Sin3a at H3K4me3-positive promoters
in mouse ES cells. Supply one U of eligible docking capacity in this
context, absent in the default scenario. These are independent docking
slots. The shared K4me2 pool cannot stand in for measured trimethylation.

Compare the same eligible pool with and without docking. Only retained
enzyme contributes additional H3K27ac loss. Follow acetylated sites and
YEATS4 recruitment. This shared substrate is a hypothesis. Nucleosome
assays in doi:10.7554/eLife.57663 report H3K27ac V/E of 0.0089 per min
for Sin3B versus 0.0077 for NuRD at 100 nM substrate. Borrow only the
ratio for this Sin3A paralog relative to the synthetic NuRD rate.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_auts2 import Auts2Recruitment
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Sin3aRetention(Auts2Recruitment):
    source = (
        "PMID 28554894. Assume one complex per promoter slot. Borrow 1 T "
        "capture at unit inputs and 2 T residence from shared reader kinetics."
    )


class Sin3aErasure(Component):
    source = "CPX-3323. Acetyl sites share the CoREST access limit. Water and acetate implicit."
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    activity = parameter((0.4 * 0.0089 / 0.0077) / (U * T), nonnegative=True)
    erase = flow(
        source=marked, target=vacant, rate=activity * active * marked, publish_total=True,
    )


complex_free = cell.stock(nucleus, "sin3a_fam60a_available", U)
eligible = cell.stock(nucleus, "sin3a_promoter_slots", U)
bound = cell.stock(nucleus, "sin3a_fam60a_retained", U)
start: dict[Stock, Quantity] = {complex_free: 1 * U, eligible: 0 * U, bound: 0 * U}
docking = Sin3aRetention(available=complex_free, complex_site=eligible, recruited=bound)
eraser = Sin3aErasure(active=bound, marked=acetylated, vacant=unmarked)
parts: tuple[Component, ...] = (
    Access(pool=complex_free).named("sin3a_fam60a_access"),
    docking, eraser,
    pt.synthesis(complex_free, 0.05 * U / T, source="Assume nuclear assembly offsets basal loss."),
    pt.degradation(complex_free, 0.05 / T, source="Assume free lifetime 20 T. Bound sets protected."),
)
