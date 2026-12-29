"""R-HSA-381283. Give PPARG2 a source, from a C/EBPbeta element.

The gap this fills. Mobile PPARG2 is declared in l09_fbxo9, which
tags it for the proteasome, and l04_pparg_rxra pairs it with RXRalpha
into the dimer that drives the whole white-adipocyte cohort this cell
builds: ELOVL3, ADIPOQ, FABP4, ANGPTL4, CEBPA, LPL, PLIN1, PLIN2,
PNPLA2, SCD, LPIN1, AGPAT2, PDK4 and the LEP element added beside
this change. That receptor had no source at all. It could only be
supplied by hand, so the clearance route in l09_fbxo9 was a loss with
nothing behind it and every target element waited on a manual pulse.
This change makes the receptor itself expressed.

How well sourced, honestly. Reactome records this as a black box and
cites Farmer 2006 (PMID 17011499, Cell Metab), which is a review of
the transcriptional control of adipocyte formation rather than a
primary measurement, and it names KLF5 and SREBF2 as regulators.
Neither has a stock in this cell, so neither is used. The activator
taken here is C/EBPbeta, specifically the LAP isoform that l04_cebpb
already translates and that l09_atf6_dapk1 already draws on: inducing
PPARG through C/EBPbeta is the step the review describes as the
canonical cascade, and it is the only one of the factors involved that
this cell can supply. That makes the identity of the activator the
weakest part of this file and the first thing to replace, with a
primary human experiment or with KLF5 and SREBF2 pools. The
architecture, one factor on one element feeding one message, is the
same as the ten sibling target genes.

What changes over time, and what sees it. One C/EBPbeta-LAP occupies a
PPARG element, the occupied element templates PPARG message off the
shared Pol II completion share, and that message loads the shared
ribosomes to make mobile PPARG2. From there the receptor pairs with
RXRalpha, and the pair reaches every element listed above, so a
C/EBPbeta pulse now raises the whole cohort together instead of one
gene at a time. It also raises what FBXO9 has to clear, which is the
other side of the same pool. No degradation is added here: the SCF
route in l09_fbxo9 is the one owner of that loss, and this file adds
only the source it was missing.

Why the default run is unchanged. C/EBPbeta-LAP starts at zero in
l04_cebpb, which needs its own message, and the element starts vacant,
so nothing is templated by default. Free RXRalpha keeps its own supply
in l10_fxr_p160, so even a supplied receptor still needs its partner
to form the dimer. The cohort therefore stays silent unless a scenario
supplies the factor, exactly as it did before.

Borrowed. The l04_nkx28 open-dependent 1/(U T) capture and 2 T
residence for the factor at the element, and the 0.001 U synthetic
locus weight the sibling PPARG target elements use. The l04_mnt
completion share and background denominator, and the shared message
decay. Translation keeps the default loading and completion, since no
mass convention is needed for a factor whose chain length is not at
issue here.

Assumed. One C/EBPbeta-LAP per element, and the LAP isoform rather
than the full-length or LIP forms, which the review does not resolve
at this promoter; LIP in particular is the dominant-negative form and
is unknown here, not zero. The element stands for the whole responsive
locus, with the two PPARG promoters and the gamma1 and gamma2
transcript forms not separated, so what is made is counted as the
gamma2 receptor the cell already uses. Rapid nuclear entry after
translation, as elsewhere in this cell.

Conditional on an adipogenic cohort. Compare PPARG message, mobile
PPARG2, the PPARG:RXRA pair, the ADIPOQ and FABP4 elements, the LEP
element and FBXO9 clearance across C/EBPbeta-LAP at fixed RXRalpha.
Count one factor and one element per occupied state. The receptor
keeps one source, here, and one loss, in l09_fbxo9. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_cebpb as factor, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_fbxo9 import mobile
from runs.expression_inventory import cytosol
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
        "per occupied element, as the PPARG target genes themselves use."
    )


vacant, occupied = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "pparg_promoter_vacant", "pparg_promoter_cebpb_lap",
))
message, inactive, engaged = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "pparg_mrna", "pparg_inactive_mrna", "pparg_ribosomes",
))
# C/EBPbeta-LAP keeps its one policy in l04_cebpb and mobile PPARG2 its one
# in l09_fbxo9, which also keeps its single loss; this file adds only the
# source. Ribosomes keep their policy in translation. Each stock declared
# here is drawn by a single component.
parts: tuple[Component, ...] = (
    PpargElement(free=factor.products["lap"], vacant=vacant, bound=occupied,
                 opened=ac.opened, closed=ac.closed).named("l07b_pparg_cebpb_binding"),
    PpargOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l07b_pparg_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_pparg_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=mobile).named("l07b_translate_pparg"),
)
# One synthetic locus weight, vacant to begin with; the factor is conditional.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (occupied, *cytosolic)},
}
