"""RUNX3 also holds beta-catenin with TCF7L1, the alternative partner.

Reactome R-HSA-8951428 (release 99, nucleoplasm): RUNX3 binds
CTNNB1:TCF7L2, with LEF1, TCF7L1 and TCF7 listed as alternative
members of the partner complex. Ito et al. 2008 (PMID 18772112,
human colorectal tumours and Runx3 mutant mice) reports a ternary
complex of RUNX3 with beta-catenin and TCF4 (TCF7L2) that attenuates
Wnt signalling. No affinity, rate or occupancy is given.

What this adds. l07_runx3_ccnd1 built that complex for TCF7L2 and
says in as many words that LEF1, TCF7L1 and TCF7 are left out. The
cell has since gained a free nuclear TCF7L1 pool (l04_tcf7l1_wnt),
so one of those alternatives can now be built. The measurement is
for TCF4: using TCF7L1 follows Reactome's listing of it as an
alternative member and the shared HMG-box contact, not a separate
experiment, and the direction is the same attenuation of Wnt output.

Reused stocks, nothing new. Nuclear RUNX3 is the pool of l09_runx3,
which MDM2 handling and the CCND1, CDKN1A, ARF and HES1 routes draw
on. Nuclear beta-catenin is the pool of l09_kdm2a, shared with the
CCND1 footprint, AXIN2, NKD2, DKK1, the TBL sites and LEF1 at MITF.
Free TCF7L1 is the pool of l04_tcf7l1_wnt, which its occupancy of
the vacant TBL1XR1 sites draws on. Each keeps its one policy with
its owner. The capture reuses RuntCapture unchanged.

Which partner limits, and what sees it. All three are scarce and
conditional, so the smallest limits: RUNX3 and TCF7L1 both arrive
only when supplied, and beta-catenin is the pool every Wnt target
competes for. The second complex therefore sharpens the existing
competition rather than adding a new sink. Each unit held takes one
beta-catenin away from the CCND1 footprint, so less cyclin D1
reaches eIF4E export and translation in l04_hhex, and away from
AXIN2, NKD2, DKK1 and the TBL sites; one TCF7L1 away from the
TBL1XR1 vacant sites and so from the TLE1 contact and the HDAC1
erasure that follow; and one RUNX3 out of reach of MDM2 until
release, in competition with the TCF7L2 complex for the same
RUNX3. Count each held unit once in RUNX3, beta-catenin and TCF7L1
totals.

Assumed. One of each per complex and the 1/(U² T) concerted
association and 2 T dwell of the TCF7L2 complex, borrowed whole.
LEF1 and TCF7 remain out: LEF1 exists in this cell only on the MYC
and MITF footprints with no free pool, and TCF7 has no stock. Both
are unknown here, not zero. The complex binds no promoter, as in
l07_runx3_ccnd1. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_tcf7l1_wnt import tcf7l1
from runs.contributions.l07_runx3_ccnd1 import RuntCapture, beta, runx3
from runs.nuclear_inventory import cell, nucleus


class AlternateCapture(RuntCapture):
    source = (
        "R-HSA-8951428 lists TCF7L1 as an alternative member of the "
        "partner complex; PMID 18772112 measured the TCF4 complex. "
        "Borrow that complex's 1/(U² T) association and 2 T dwell "
        "whole. The substitution is Reactome's reading, not a "
        "separate measurement."
    )


held = cell.stock(nucleus, "runx3_ctnnb1_tcf7l1", U)
# RUNX3, nuclear beta-catenin and free TCF7L1 each keep their one
# policy, in l09_runx3, l09_kdm2a and l04_tcf7l1_wnt. The held complex
# is drawn only by its own escape.
parts: tuple[Component, ...] = (
    AlternateCapture(runx=runx3, beta=beta, factor=tcf7l1,
                     held=held).named("l04_runx3_ctnnb1_tcf7l1_capture"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
