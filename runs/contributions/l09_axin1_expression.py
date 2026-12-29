"""R-HSA-5251555. The AXIN1 gene is transcribed and translated into mobile AXIN.

PMID 9230313 (Zeng et al. 1997, abstract read; mouse Fused locus): Axin is
the product of the Fused gene and its dose inhibits Wnt signalling, the
original evidence that the amount of this scaffold, not just its activity,
sets pathway output. PMID 15735151 and PMID 23256519 are the event's other
references. None of the three reports an AXIN1 promoter element, a factor at
it, or a rate.

What this module changes. `mobile_axin` is declared in l06_cdk14 with a
start of 1 U and had no supply of any kind, while four components spend or
hold it: the WNT:LRP6 recruitment of l06_cdk14, the PI(4,5)P2-dependent
AMER1 recruitment of l06_amer1, the APC-AXIN destruction complex of
l12_apc_axin, and the Arkadia-SMAD7 scaffold of l09_axin1. The pool could
only fall. This module owns its supply and declares no new protein pool.

No loss owner is claimed here. The characterized route for AXIN1 protein
loss is tankyrase PARsylation followed by RNF146, which this cell does not
build; adding a borrowed first-order loss now would pull the existing 1 U
pool to a different steady state and move every comparison the four
consumers above are set up for. So the approximation is explicit: supply
replenishes the pool, nothing retires the free form, and over a long run
free AXIN accumulates rather than reaching a steady state. The supply is
small, so this matters for long runs, not for the illustrative pulses in
these modules. Whoever builds the tankyrase route owns the loss.

Which promoter and transcript. One AXIN1 promoter, present and open: no
repressor or activator is characterized for it in this evidence, so none is
invented. Transcription is the shared route the other genes here use, so the
transcript takes its share of polymerase completion against the ACTB and
ALDH2 load of runs.contributions.transcription and the accessible fraction
of runs.accessibility, then the message competes for the shared ribosomes of
runs.contributions.translation. AXIN1 output therefore responds to chromatin
state and transcriptional load, which are existing cell state.

How the output feeds a process already in this cell. Mobile AXIN is the
limiting scaffold shared between four routes, so added AXIN raises
destruction-complex throughput in l12_apc_axin, which tags beta-catenin for
the proteasome, and at the same time feeds the Wnt-receptor sink of
l06_cdk14 and l06_amer1 that withholds it, and the SMAD7 clearance scaffold
of l09_axin1. The transcript also debits the shared polymerase share and
ribosomes, so every other message sees a little less of both.

Fixed at source while here: `mobile_axin` is spent by several components and
had no sharing policy, so a depleted pool could be over-drawn. Its owner's
file l06_cdk14 now carries one Access policy for it, as the avoid list
requires, in the owner's file and nowhere else.

Measured, borrowed and assumed. Measured: 862 aa, about 95.7 kDa (UniProt
O15169). Borrowed: the l04_mnt completion share and its message decay, and
the l04_cebpa mass convention of 35.9 kDa at 1/T for the ribosome dwell.
Assumed and replaceable: one lumped promoter at 0.001 U, matching the other
promoters in this cohort, with no sequence, position or regulation. That
amount and the borrowed share together absorb promoter strength, message
yield and copy number, none of which is measured here.

The default cell gains a small AXIN1 message and a slow addition to a pool
that starts at 1 U, where before the pool was fixed. The `--sc01` scenario
is untouched. Compare the message, mobile AXIN, the APC-AXIN degron route
and tagged beta-catenin with the promoter at 0.001 U and at zero.
Implemented, not executed. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l06_cdk14 import axin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Axin1Template(MNTTemplate):
    source = (
        "No AXIN1 promoter element or factor is reported in PMID 9230313, "
        "15735151 or 23256519. Borrow the l04_mnt completion share per "
        "available promoter and its message decay, with one open promoter."
    )


promoter = cell.stock(nucleus, "available_axin1_promoter", U)
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "axin1_mrna", "axin1_inactive_mrna", "axin1_ribosomes"))
# Mobile AXIN keeps its declaration, start and sharing policy in l06_cdk14;
# this module owns its supply only, and no component owns its loss yet.
parts: tuple[Component, ...] = (
    Axin1Template(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=promoter, message=message).named("l09_axin1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_axin1_message_decay"),
    # 862 aa, about 95.7 kDa (UniProt O15169), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=axin,
                   turnover=(35.9 / 95.7) / T).named("l09_axin1_translation"),
)
# The promoter is genomic, present and open; no regulator is characterized.
start: dict[Stock, Quantity] = {promoter: 0.001 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U}
