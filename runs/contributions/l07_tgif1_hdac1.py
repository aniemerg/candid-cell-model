"""R-HSA-2186607. TGIF1 on DNA-bound SMAD holds an HDAC1.

Wotton 1999 (PMID 10199400, Cell) describes TGIF as a Smad
corepressor that brings histone deacetylase to Smad target
promoters. Melhuish 2001 (PMID 11427533) reports that the paralog
TGIF2 interacts with HDAC1 and represses transcription. Neither
gives an affinity, rate or occupancy.

TGIF1 masking of DNA-bound SMAD2:SMAD4 is already in l04_tgif1, at
the SMAD reporter and at the optional CDKN2B site, with corepressors
assumed available. Deepen only the next step and make that
corepressor finite. One free HDAC1 of l07_cbx4_sumo docks on a
TGIF1-masked site. TGIF1 cannot leave while HDAC1 is docked. So the
same SMAD and TGIF1 give longer masking, less reporter output and
less p15, when HDAC1 is available.

HDAC1 is the partner that limits: it starts absent and each docked
site withholds one from the DNMT3A reader, SKOR2, MITR, MIER2,
HIPK1 and the DDX5 and DDX17 contacts, and from SUMO handling and
KCTD21 tagging. TGIF2 is not in the cell and is not added. SMAD3
trimers are not masked by TGIF1 here, so they are left out.

The masked state stays silent as before, so docking deepens
repression only by holding TGIF1 longer. No acetyl mark is tracked
at these sites. The fixed silent state absorbs local deacetylation
by the docked enzyme, and competition with p300 is not assigned.

Conditional on TGIF1, HDAC1 and nuclear SMAD2:SMAD4, all absent by
default. Compare equal SMAD and TGIF1 with 0 or 0.5 U HDAC1. Count
each docked site once in footprint, SMAD pair, TGIF1 and HDAC1. No
protein supply or loss is added. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_tgif1 as tgif
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class HdacDock(NucleosomeContact):
    source = (
        "PMID 10199400, 11427533. One HDAC1 per TGIF1-masked site. "
        "Borrow the 1/(U T) capture and 2 T residence used for HDAC1 "
        "on the DNMT3A reader."
    )


reporter, cdkn2b = docked = tuple(cell.stock(nucleus, key, U) for key in (
    "smad_reporter_tgif1_hdac1", "cdkn2b_smad_tgif1_hdac1",
))
# HDAC1 has its one policy in l07_hdac1_sumo. Each masked site is now
# drawn by TGIF1 release and by this dock, so its policy is added in
# its owner's file, l04_tgif1. Each docked state is drawn only by its
# own release.
parts: tuple[Component, ...] = (
    HdacDock(reader=hdac, free=tgif.masked, bound=reporter).named("l07b_tgif1_hdac1_reporter_dock"),
    HdacDock(reader=hdac, free=tgif.held, bound=cdkn2b).named("l07b_tgif1_hdac1_cdkn2b_dock"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in docked}
