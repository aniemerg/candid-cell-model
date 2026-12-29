"""H3K18 acetylation gives a second signal to the existing YEATS4 pool.

Q92793 IDA 587114 and mouse fibroblast work PMID 21131905 motivate
CREBBP-dependent K18 writing. Reserve 0.25 U for the disjoint K18/K23 cohort
in l09_uhrf1. The remaining 3.75 U belong to the same four
H3 equivalents. Compare 0.5 U of additional acetyl-CoA assigned to K18
with the default no additional allocation. K27 retains its buffered
allocation and SMAD-bound CREBBP is unavailable to both routes.

O95619 IDA 89877 and PMC6611172 Fig 3A,B support K18ac recognition.
Reported single-acetyl peptide Kd values are 36 and 81 micromolar for
K18 and K27. Borrow only the inverse relative ratio for recruitment,
assuming equal release. Treat marks as independent encounter signals.
Their joint distribution is unknown, so omit bivalent enhancement.
Existing reader release, SRCAP competition and docking limits apply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import acetylation as ac, protein_turnover as pt
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class K18Writing(Component):
    source = "Q92793 GO:0043993. Borrow K27 activity at 1 U donor. Protons implicit."
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(
        rate=activity * enzyme * acceptor * donor,
        per_cycle=[spend(1, acceptor), spend(1, donor), form(1, marked), form(1, coa)],
        publish_extent=True,
    )


class K18Recognition(Component):
    source = "O95619 GO:0140044. Scale the K27 encounter constant, retaining a single dock."
    signal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docks: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    relative = parameter(81 / 36, nonnegative=True)
    recruit = cycle(
        rate=relative * ac.yeats4.association * signal * free * docks,
        per_cycle=[spend(1, free), spend(1, docks), form(1, bound)],
        publish_extent=True,
    )


k18 = cell.stock(nucleus, "h3k18_free", U)
k18ac = cell.stock(nucleus, "h3k18_ac", U)
donor = cell.stock(nucleus, "k18_acetyl_coa", U)
coa = cell.stock(nucleus, "k18_released_coa", U)
start: dict[Stock, Quantity] = {k18: 3.75 * U, k18ac: 0 * U, donor: 0 * U, coa: 0 * U}
writer = K18Writing(enzyme=ac.crebbp, acceptor=k18, marked=k18ac, donor=donor, coa=coa)
reader = K18Recognition(
    signal=k18ac, free=ac.yeats4_free, docks=ac.free_ac_docks, bound=ac.yeats4_bound,
)
parts: tuple[Component, ...] = (
    writer, reader, RemodelerAccess(pool=ac.crebbp).named("crebbp_access"),
    pt.synthesis(ac.crebbp, 0.05 * U / T, source="Assume replacement balances basal loss."),
    pt.degradation(ac.crebbp, 0.05 / T, source="Assume 20 T free lifetime as for p300."),
)
