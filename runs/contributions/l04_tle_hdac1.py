"""Recruit HDAC1 to TLE-held WNT sites and erase local acetylation.

R-HSA-4641231. PMID 11266540 reports Groucho-related corepressors on
every Tcf/Lef factor, and PMID 19460168 reports Groucho/TLE binding to
LEF-1 for HDAC-dependent repression. The event also cites PMID
10485845, PMID 20405012 and PMID 10559189, not consulted here. TLE2,
TLE3 and TLE4 are listed as alternatives. Only the TLE1 tetramer
states are given a dock. The TLE2, TLE3 and TLE4 contacts of
l07_tle2, l07_tle3 and l04_tle4 are left without one for now.

One free HDAC1 docks on each TLE1-held state: the TCF7L2 site of
l07_tle1, its AXIN2 cohort, and the TCF7L1 site of l04_tcf7l1_wnt.
Assume one HDAC1 per tetramer and that the tetramer cannot leave
while HDAC1 is docked, which lengthens the block. Docked HDAC1
removes acetyl groups with the NuRD scale used for MIER2, on H3K27ac
as the representative shared substrate. Site preference at WNT
promoters is unknown. One acetate is counted per removal.

Free HDAC1 held here is withheld from DNMT3A, MIER2, DAXX, SKOR2 and
its other users. Erasure lowers the acetylated sites read by BRD4 and
YEATS4, and the longer block lowers beta-catenin and TBL recruitment
and AXIN2 message. Compare TLE1 pulses at fixed HDAC1 and sites.
Count one HDAC1, one tetramer and one site per docked state.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_tcf7l1_wnt as alt, l07_tle1 as tle
from runs.contributions.l04_mier2 import MierErasure
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class TleHdacDock(NucleosomeContact):
    source = (
        "PMID 19460168. Assume 1/(U T) capture of free HDAC1 by a "
        "TLE1-held site and 2 T residence, as for other HDAC1 docks."
    )


class TleErasure(MierErasure):
    source = "Borrow NuRD 0.4/(U T) for docked HDAC1 on H3K27ac. Water buffered."


acetate = cell.stock(nucleus, "tle_hdac1_released_acetate", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {acetate: 0 * U}
for label, held in (("tcf7l2", tle.tbl_bound), ("axin2", tle.axin_bound), ("tcf7l1", alt.blocked)):
    docked = cell.stock(nucleus, f"wnt_{label}_tle1_hdac1", U)
    start[docked] = 0 * U
    parts += (
        TleHdacDock(reader=hdac, free=held, bound=docked).named(f"l04_{label}_tle1_hdac1_dock"),
        TleErasure(active=docked, before=acetylated, after=unmarked,
                   released=acetate).named(f"l04_{label}_tle1_hdac1_erasure"),
    )
