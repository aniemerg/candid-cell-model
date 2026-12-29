"""MTA2 diverts HDAC2 and RBBP4 into a second NACC2-recruitable NuRD.

O94776, R-HSA-9938437. PMID 22926524 supports NACC2 dimer recruitment
of NuRD to the human MDM2 internal promoter. Treat existing NACC2
footprints as dimer units. Assume an MTA2 homotypic core can substitute
for the MTA1 version, borrowing its 2:2:4 architecture and assembly law
(PMID 27098840, S221112472031439X). Select MBD3-GATAD2A and CHD4
with one CDK2AP1 unit. Keep the same illustrative pooled H3K27
activity before and after recruitment. No separate motor step assigned.

At fixed NACC2, MTA1, HDAC2 and RBBP4 compare added MTA2 versus
none. Follow both silent fractions, MDM2 translation and HDAC2 left
for other loci. Include two MTA2, two HDAC2 and four RBBP4 from
completed core onward. One primed site enters each silent complex.
The 33.525 and 33.203 h primary hepatocyte half-lives (PMID 29449567)
do not identify free versus assembled forms or set a T conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions import l07_nurd_core as c, l07_nurd_bridge as b
from runs.contributions import l07_chd4_nurd as motor, l07_nacc2 as target
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


mta2, bare, single, full, core, bridged, assembled, silent = states = tuple(
    cell.stock(nucleus, "mta2_" + key, U) for key in (
        "free", "hdac2", "hdac2_rbbp4", "hdac2_two_rbbp4",
        "nurd_core", "mbd3_gatad2a", "chd4_nurd", "nacc2_mdm2"
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    pt.synthesis(mta2, 0 * U / T, source="Optional imported MTA2 pulse."),
    pt.degradation(mta2, 0.05 / T, source="Borrow free NuRD subunit 20 T lifetime."),
    c.MtaPair(reader=c.hdac2, free=mta2, bound=bare).named("mta2_arm"),
    c.CoreCompletion(bare=bare, single=single, full=full, rbbp=c.rbbp4, product=core).named("mta2_core"),
    pt.degradation(core, 0.05 / T, source="Match MTA1 core loss including all incorporated subunits."),
    b.NuRDBridge(available=core, mbd=b.mbd3, gatad=b.gatad2a, bound=bridged).named("mta2_bridge"),
    motor.Chd4Assembly(available=bridged, mbd=motor.chd4, gatad=motor.partner, bound=assembled).named("mta2_motor"),
    target.NaccContact(scaffold=target.primed, partner=assembled, assembled=silent).named("mta2_mdm2"),
    *(RemodelerAccess(pool=s).named(f"mta2_access_{i}")
      for i, s in enumerate((mta2, bare, core, bridged, assembled))),
    *(Deacetylation(catalyst=s, substrate=acetylated, recovered=unmarked).named(f"mta2_erase_{i}")
      for i, s in enumerate((core, bridged, assembled, silent))),
)
