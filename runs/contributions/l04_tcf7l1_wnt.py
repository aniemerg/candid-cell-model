"""Let TCF7L1 take WNT sites from TCF7L2 and hold them with TLE1.

R-HSA-8944352. TCF7L2 occupancy of the optional WNT sites is in
l09_tbl1xr1 and its TLE1 block in l07_tle1. The event lists TCF7L1 as
an alternative. PMID 11266540: every Tcf/Lef family member interacts
with Groucho-related corepressors, and any Tcf could be repressed by
them in a reporter assay. PMID 15768032 and PMID 19460168 support
Groucho/TLE binding to Tcf/Lef in the absence of nuclear beta-catenin
and competition between the two.

Assume TCF7L1 recognizes the same sites as TCF7L2 with the same
contact rates, one factor per site. A TCF7L1 site can bind one TLE1
tetramer. No beta-catenin and TBL recruitment is added for TCF7L1
sites, which treats it as a repressor only. Whether beta-catenin
activates or removes TCF7L1 at these sites is unresolved and is not
set to zero by evidence. Supply TCF7L1 as an optional nuclear pulse.

Sites held by TCF7L1 are withheld from TCF7L2, so beta-catenin and
TBL recruitment and the paired MYC enhancer contact in l07_tcf7l2_myc
fall, and more nuclear beta-catenin and TLE1 are used or left
elsewhere. Compare TCF7L1 at fixed TCF7L2, sites and TLE1. Count one
site and one TCF7L1 per occupied state and four TLE1 chains per
tetramer. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_tle1 import TleContact, tetramer
from runs.contributions.l09_tbl1xr1 import TcfOccupancy, vacant
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Tcf7l1Occupancy(TcfOccupancy):
    source = (
        "PMID 11266540. Assume the TCF7L2 site contact: reversible "
        "1/(U T) capture and 2 T residence, one factor per site."
    )


class Tcf7l1Tle(TleContact):
    source = "PMID 11266540. Borrow the TLE1 contact on TCF7L2 sites, 1/(U T) and 2 T residence."


tcf7l1, site, blocked = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_tcf7l1", "tbl_wnt_tcf7l1", "tbl_tcf7l1_tle1",
))
parts: tuple[Component, ...] = (
    synthesis(tcf7l1, 0 * U / T, source="Optional nuclear TCF7L1 pulse."),
    degradation(tcf7l1, 0.1 / T, source="Assume 10 T free lifetime as for other nuclear factors."),
    Access(pool=tcf7l1).named("l04_tcf7l1_access"),
    Tcf7l1Occupancy(inhibitor=vacant, partner=tcf7l1, bound=site).named("l04_tcf7l1_wnt_occupancy"),
    Access(pool=site).named("l04_tcf7l1_site_access"),
    Tcf7l1Tle(reader=tetramer, free=site, bound=blocked).named("l04_tcf7l1_tle1"),
    # TLE1 release here and HDAC1 docking in l04_tle_hdac1 both draw on the blocked state.
    Access(pool=blocked).named("l04_tcf7l1_tle1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
