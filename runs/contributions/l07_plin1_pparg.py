"""PLIN1 from a PPARG:RXRA element with ASCOM, coating the droplet.

R-HSA-9859007 puts PLIN1 among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 16380219 and
listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human, loss of function. Perera 2006 (PMID 16380219, Gene)
reduced PPARgamma with an antisense oligonucleotide in primary human
adipocytes before induction and found 278 significantly down-regulated
genes, with a documented PPRE upstream of eight of them and PPARgamma
binding confirmed by chromatin immunoprecipitation. The abstract does
not say whether PLIN1 was among those eight, so the element here is
asserted in the shape Reactome gives.

Measured, mouse promoter. Arimura 2004 (PMID 14704148, J Biol Chem)
analysed the 5'-flanking region of the mouse perilipin gene to explain
its adipocyte-exclusive expression and treated differentiating 3T3-L1
adipocytes with a PPARgamma agonist, concluding that PPARgamma
regulates perilipin expression. So the direction and the promoter
analysis are mouse adipocyte results, borrowed here for the one human
PPARgamma2 cohort; no occupancy, element position or fold change is
taken, and the element carries no ligand condition of its own, for the
reason set out in l07_fabp4_pparg.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the PLIN1 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

One owner for a coat protein that had none. l06_cidec declared droplet
PLIN1 and started it at zero with neither a source nor a loss: the
CIDEC docking that needs it could only run on a hand-set amount. This
file owns both now. Translation stands for synthesis and targeting to
the droplet surface in one step, which is a lump: PLIN1 is translated
in the cytosol and recruited to the droplet monolayer, and the
unrecruited cytosolic pool is not separated here, so every completed
chain counts as coat. The loss borrows the 10 T free CIDEC lifetime of
the same file; droplet-bound perilipin is reported to be stabilised by
its droplet, so this is likely too fast for the coated fraction and is
replaceable. The sharing policy that the second draw now needs was
added in l06_cidec, the owner of the stock, and nothing else there
changed.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA, ELOVL5, FABP4, LPIN1, LPL, PDK4 and ACSL1 elements and the
ELOVL3 cohort of l10_pparg, and holds one assembled KMT2D or KMT2C
complex away from enhancer H3K4 methylation; the message draws the
shared ribosome pool. Then each PLIN1 docks one CIDEC dimer in
l06_cidec into an enhanced contact unit, and those units move intact
triacylglycerol from the small-droplet pool of l03_cidea into the large
droplet at twice the rate of a bare dimer, where PNPLA2 then works at
its own surface-limited coefficient. So a PPARgamma2 pulse now reaches
droplet growth, and it does so only where CIDEC is also supplied,
which is the matched-PLIN1 comparison l06_cidec was built for, now
driven by the receptor instead of by a number.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D,
free KMT2C and CIDEC delivery are all optional pulses in their owners,
so no coat is made in the generic baseline, exactly as before this
change. Compare a PPARgamma2 pulse at low and high assembled KMT2D at
matched CIDEC, and follow the message, droplet PLIN1, free and docked
CIDEC dimers, small and large droplet triacylglycerol, and the pair and
WRAD complexes the other elements lose. Implemented and parsed only,
not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l04_acsl1_pparg as ascom, l06_cidec as droplet, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the PLIN1 label.
promoter, amounts, message = ascom.ascom_message("plin1")
engaged = cell.stock(cytosol, "plin1_ribosomes", U)
# The message is drawn only by its decay. Droplet PLIN1 keeps its
# declaration and start in l06_cidec, where its sharing policy was
# added; its source and loss are owned here.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=droplet.plin).named("l07_translate_plin1"),
    pt.degradation(droplet.plin, 0.1 / T,
                   source="Borrow the 10 T free CIDEC lifetime of l06_cidec. Droplet-bound "
                          "perilipin is likely longer lived, so this is an upper bound on loss."),
)
# No ribosomes engaged at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U}
