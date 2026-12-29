"""R-HSA-381283. A C/EBPbeta element feeds the existing PPARG message.

Correction to an earlier draft of this file. It first claimed mobile
PPARG2 had no source and gave it a message, a decay and a translation
of its own. That was wrong: l04_vstm2a already owns the PPARG2 message,
its decay and the one translation into the mobile receptor, driven by
BMP4 receptor occupancy and nuclear SMAD1/4 with a VSTM2A-dependent
increment. This file now adds only what was actually missing, a second
transcriptional input to that same message, and declares no message,
no translation and no loss.

What is new. l04_vstm2a drives PPARG2 message from the BMP and SMAD
route alone. The adipogenic cascade's other input to this gene is
C/EBPbeta, and this cell translates the LAP isoform in l04_cebpb and
already draws on it in l09_atf6_dapk1. Here one C/EBPbeta-LAP occupies
a PPARG element and the occupied element templates into the existing
PPARG2 message, so the two inputs add on one transcript rather than
running as parallel genes.

How well sourced, honestly. Reactome records this as a black box and
cites Farmer 2006 (PMID 17011499, Cell Metab), a review of the
transcriptional control of adipocyte formation, naming KLF5 and SREBF2
as regulators. Neither has a stock here, so neither is used, and the
primary reference for the C/EBPbeta step is the review rather than an
experiment in this packet. The identity of the activator is therefore
the weakest part of this file and the first thing to replace, with a
primary human experiment or with KLF5 and SREBF2 pools. The
architecture, one factor on one element feeding an existing message,
is the same as the ten PPARG target genes this cell already builds.

What sees it. More PPARG2 message means more mobile receptor from the
l04_vstm2a translation, hence more PPARG:RXRA pair in l04_pparg_rxra,
hence more drive at every element that pair reaches: ELOVL3, ADIPOQ,
FABP4, ANGPTL4, CEBPA, LPL, PLIN1, PLIN2, PNPLA2, SCD, LPIN1, AGPAT2,
PDK4 and the LEP element added beside this change, where occupancy
represses instead. It also means more for the SCF-FBXO9 route in
l09_fbxo9 to clear, which keeps the one loss on that pool. Because
C/EBPbeta and the BMP route now share one message, raising either
competes with the other for nothing and simply adds; what they do
compete for is the shared Pol II completion share and, downstream, the
ribosomes that l04_vstm2a's translation uses.

Why the default run is unchanged. C/EBPbeta-LAP starts at zero in
l04_cebpb, which needs its own message, and the element starts vacant,
so nothing is templated by default and the BMP route is left as it
was.

Borrowed. The l04_nkx28 open-dependent 1/(U T) capture and 2 T
residence for the factor at the element, and the 0.001 U synthetic
locus weight the sibling PPARG target elements use. The l04_mnt
completion share and background denominator.

Assumed. One C/EBPbeta-LAP per element, and the LAP isoform rather
than the full-length or LIP forms, which the review does not resolve
at this promoter; LIP in particular is the dominant-negative form and
is unknown here, not zero. The element stands for the whole responsive
locus, with the two PPARG promoters and the gamma1 and gamma2
transcript forms not separated, which is already l04_vstm2a's
convention for this message.

Conditional on an adipogenic cohort. Compare PPARG2 message, mobile
PPARG2, the PPARG:RXRA pair, the ADIPOQ and FABP4 elements, the LEP
element and FBXO9 clearance across C/EBPbeta-LAP at fixed BMP input,
which separates the two inputs to the one message. Count one factor
and one element per occupied state. The message keeps its one decay
and the receptor its one translation and one loss, all elsewhere.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_cebpb as factor, l04_vstm2a as route, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.nuclear_inventory import cell, nucleus


class PpargElement(PromoterBinding):
    source = (
        "R-HSA-381283, a Reactome black box citing the Farmer 2006 review "
        "(PMID 17011499). One C/EBPbeta-LAP per element, standing for the "
        "canonical induction of PPARG in the adipogenic cascade. Borrow the "
        "l04_nkx28 open-dependent 1/(U T) capture and 2 T residence. No "
        "occupancy, rate or fold is measured for this promoter here."
    )


class PpargOutput(MNTTemplate):
    source = (
        "PMID 17011499, direction only. Borrow the l04_mnt completion share "
        "per occupied element, writing into the PPARG2 message l04_vstm2a "
        "owns, so the BMP and C/EBPbeta inputs add on one transcript."
    )


vacant, occupied = states = tuple(cell.stock(nucleus, key, U) for key in (
    "pparg_promoter_vacant", "pparg_promoter_cebpb_lap",
))
# C/EBPbeta-LAP keeps its one policy in l04_cebpb. The PPARG2 message, its
# decay, the translation into the mobile receptor and that receptor's single
# SCF-FBXO9 loss all stay with l04_vstm2a and l09_fbxo9; this file adds one
# input and nothing else. Each stock declared here has a single spender.
parts: tuple[Component, ...] = (
    PpargElement(free=factor.products["lap"], vacant=vacant, bound=occupied,
                 opened=ac.opened, closed=ac.closed).named("l07b_pparg_cebpb_binding"),
    PpargOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=route.message).named("l07b_pparg_output"),
)
# One synthetic locus weight, vacant to begin with; the factor is conditional.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, occupied: 0 * U}
