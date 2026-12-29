"""FABP4 (aP2) from its PPARG:RXRA enhancer with ASCOM, into the carrier.

R-HSA-9843900 puts FABP4 among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMIDs 10425206 and
27110487 and listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators
without stoichiometry.

Measured, and better supported than the other targets in this family.
This gene is where the heterodimer was found. Tontonoz 1994 (PMID
7838715, already cited by l04_pparg_rxra for the pair itself)
identified the aP2 enhancer activity ARF6 in adipocyte nuclear
extracts as the PPARgamma:RXRalpha heterodimer, so the element modeled
here is the one that defined the complex rather than an element
asserted by analogy. Pelton 1999 (PMID 10425206, Biochem Biophys Res
Commun) then showed both natural and synthetic PPARgamma agonists
giving time- and dose-dependent increases in aP2 mRNA in primary human
monocytes and in THP-1 cells, which is human, agonist-dependent and at
the message level, though in a monocyte rather than an adipocyte.
Barquissau 2016 (PMID 27110487), the event's other reference, supplies
the human adipocyte PPAR-agonist expression context. None of them
gives an occupancy, an elongation rate or a figure this model can use
as a weight.

On the agonist dependence. Pelton 1999 measures induction by agonist,
and the element built here carries no ligand condition of its own. The
ligand dependence lives elsewhere in this cell and reaches this
element through the shared pair: in l07_pparg_corepressor an agonist
frees the pair from NCOR1, and in l07_pparg_coactivator a PPARgamma
ligand recruits core Mediator to an occupied promoter while an RXR
ligand recruits NCOA1 instead. So more agonist means more free pair
for every PPARgamma element including this one, which is the right
sign through an indirect route. A ligand condition on the element
itself would double-count that and is left out on purpose.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the FABP4 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

One owner for the carrier's source. l07_fabp4_pparg_gk introduced apo
FABP4 with a zero-rate optional supply standing for an unmodeled
adipocyte source. A translated product may not also have an effective
supply, and that placeholder contributed nothing at its default rate,
so it was removed there and the translation here takes its place; the
loss, the apo policy and everything else in that file are unchanged.
The carrier is now made by the receptor that induces it, which is the
measured relation, instead of by a hand-set number.

What another component sees. More FABP4 means more loaded carrier
taking free oleate from l01_lipe away from ACSL1 activation and the
other oleate users, more nuclear carrier handing that acid to the
glycerol kinase element of l07_pparg_gk_ncor1 with one p300 of
l07_auts2, which displaces NCOR1 back to PPARalpha masking, SETD5 and
the LXR holds, and so more glycerol kinase message and more capture of
the glycerol the same lipolysis releases. The element also draws the
one PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2,
ANGPTL4, CEBPA, ELOVL5 and ACSL1 elements and the ELOVL3 cohort of
l10_pparg, and holds one assembled KMT2D or KMT2C complex away from
enhancer H3K4 methylation; the message draws the shared ribosome pool.
So this closes a loop the cell could not close before: the receptor
induces the carrier that brings it its own ligand. The loop is
positive, and nothing here limits it except the pair, the element
weight, the carrier's 10 T lifetime and the free oleate supply.

Assumed. Standard translation and message decay, with rapid folding
into the cytosolic apo pool and no separate maturation. Total
hepatocyte FABP4, 3.97e4 copies per cell (PMID 35579278, EV2 Tab3 row
3564), is not an adipocyte value and is not used here either, as
l07_fabp4_pparg_gk already noted.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so no carrier is made
in the generic baseline, exactly as before this change. Compare a
PPARgamma2 pulse at low and high assembled KMT2D, and follow the
message, apo and loaded carrier, nuclear carrier, the coactivated
glycerol kinase element, free oleate and p300, and the pair and WRAD
complexes the other elements lose. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_acsl1_pparg as ascom, l07_fabp4_pparg_gk as carrier, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the FABP4 label.
promoter, amounts, message = ascom.ascom_message("fabp4")
engaged = cell.stock(cytosol, "fabp4_ribosomes", U)
# The message is drawn only by its decay. Apo FABP4 keeps its
# declaration, start, loss and sharing policy in l07_fabp4_pparg_gk and
# is only produced here.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=carrier.apo).named("l07_translate_fabp4"),
)
# No ribosomes engaged at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U}
