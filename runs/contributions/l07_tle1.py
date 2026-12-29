"""Q04724. PMID 24596249 supports TLE1 Q-domain tetramers and
TCF-associated Wnt repression. PMID 11809808 supports TCF-dependent
Axin2 response. Apply repression to an optional AXIN2 cohort as a
hypothesis. Here the existing vacant AXIN2 state includes buffered
resident TCF as in NKD2. A second distinct site holds explicit
TCF7L2 in l09_tbl1xr1. Assume one competent TLE1 tetramer blocks
productive beta-catenin recruitment per site until release. This
is functional exclusion, without requiring physical displacement.

Compare AXIN2 message and translated Axin available to APC with
and without competing TBL locus. Add blocked AXIN2 to promoter
balance and blocked TBL site to TCF7L2 count. Each new bound state
and free tetramer carry four TLE1 chains. Supply preassembled
competent units only, conserved over this short binding pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_axin2 import vacant
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_tbl1xr1 import site
from runs.nuclear_inventory import cell, nucleus


class TleContact(NucleosomeContact):
    source = (
        "Borrow 1/(U T) association and 2 T residence for both "
        "TCF contacts from TBL site binding. Assume permissive local chromatin."
    )


tetramer, axin_bound, tbl_bound = (
    cell.stock(nucleus, name, U) for name in ("tle1_tetramer", "axin2_tcf_tle1", "tbl_tcf7l2_tle1")
)
parts: tuple[Component, ...] = (
    TleContact(reader=tetramer, free=vacant, bound=axin_bound).named("tle1_axin2"),
    TleContact(reader=tetramer, free=site, bound=tbl_bound).named("tle1_tbl"),
    RemodelerAccess(pool=vacant).named("axin2_tcf_access"),
    RemodelerAccess(pool=tetramer).named("tle1_tetramer_access"),
    # TLE1 release here and HDAC1 docking in l04_tle_hdac1 both draw on the blocked states.
    RemodelerAccess(pool=axin_bound).named("axin2_tcf_tle1_access"),
    RemodelerAccess(pool=tbl_bound).named("tbl_tcf7l2_tle1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tetramer, axin_bound, tbl_bound)}
