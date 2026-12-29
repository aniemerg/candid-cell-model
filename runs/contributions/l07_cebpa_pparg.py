"""CEBPA from a PPARG:RXRA element with ASCOM, into the existing message.

R-HSA-9856486 puts CEBPA among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 16380219 and
listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human, loss of function. Perera 2006 (PMID 16380219, Gene,
the same reference l04_acsl1_pparg uses for ACSL1) profiled primary
human adipocytes through differentiation, then reduced PPARgamma with
an antisense oligonucleotide before induction and found 278
significantly down-regulated genes; eight carried a previously
documented PPRE upstream and chromatin immunoprecipitation confirmed
PPARgamma binding. That is direction and PPARgamma dependence in
primary human cells. The abstract does not say whether CEBPA was among
the eight with a confirmed site, so the element here is asserted in the
shape Reactome gives, with no occupancy, position or fold change taken.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the CEBPA label and the existing message, so the
element, the PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one
held KMT2D or KMT2C WRAD complex standing for the ASCOM core, the
single productive state and its weight keep the ACSL1 form and rates:
0.001 U element weight, 1/(U T) entry and 0.5/T escape for the pair,
1/(U T) capture and 0.5/T release for one assembled complex, and the
MNT completion weight per element holding ASCOM.

What another component sees. The CEBPA message of l04_cebpa had no
source: it started at zero and only calreticulin capture drew it, so
the whole C/EBPalpha branch stood idle without a hand-set pulse.
Feeding the same message means the two existing alternative
initiations, p42 and p30, split it as they already do, the
RNA-binding calreticulin of l04_cebpb competes for it against the
CEBPB message, and nuclear p42 then reaches its three existing
consumers: silencing of the E2F-occupied MYC promoter in
l04_myc_cebpa, which pulls back MYC message, MYC:MAX dimers and the
loci under them; the GATA2 contact of l07_gata2; and TRIB1-COP1 and
TRIB2-COP1 tagging in l07_egr1_trib1 and l12_trib2. The element also
draws the one PPARgamma2:RXRalpha pair, competing with the ADIPOQ,
AGPAT2, ANGPTL4 and ACSL1 elements and the ELOVL3 cohort of
l10_pparg, and holds one assembled KMT2D or KMT2C complex away from
enhancer H3K4 methylation. The message draws the shared ribosome pool
through the two translations already there.

A message with a source needs a loss. l04_cebpa held a stable pulse.
Add the standard decay of the free message here, as l07_oct4_autoloop
did for the OCT4 message. The calreticulin-held fraction is not drawn
by it and so outlasts the free one; that is a consequence of the
existing states, not a measured protection. The message now has two
draws, so its one sharing policy was added in its owner's file,
l04_cebpa, and nothing else there changed.

The loop is deliberately left open. Wu 1999 (PMID 10078198, Mol Cell)
found C/EBPalpha-deficient mouse adipocytes failing to induce
endogenous PPARgamma, so the measured relation is mutual and the
return arm would close a positive loop. No CEBPA-responsive element
exists on the PPARgamma locus in this cell, and the mouse knockout
gives no element, so that arm is unknown here, not zero. Closing it
would change the behavior of this element substantially and belongs to
whoever builds the PPARG locus.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so the branch is
silent in the generic baseline, and the myeloid calreticulin pool of
l04_cebpa is separately optional. Compare a PPARgamma2 pulse at low
and high assembled KMT2D, and follow the message, p42 and p30, the
silenced MYC slot, and the pair and WRAD complexes the other elements
lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_acsl1_pparg as ascom, l04_cebpa as target, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

# Element, pair occupancy, held ASCOM core, both outputs and the one
# policy on the occupied element come from the ACSL1 factory with the
# CEBPA label. Passing the existing message keeps its declaration,
# start and both translations with their owner, l04_cebpa.
promoter, amounts, _ = ascom.ascom_message("cebpa", message=target.message)
inactive = cell.stock(cytosol, "cebpa_inactive_message", U)
parts: tuple[Component, ...] = (
    *promoter,
    tr.MessageDecay(message=target.message, inactive=inactive).named("l07_cebpa_message_decay"),
)
# No shortened cohort at the start.
start: dict[Stock, Quantity] = {**amounts, inactive: 0 * U}
