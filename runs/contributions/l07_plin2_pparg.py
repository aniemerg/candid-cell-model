"""PLIN2 from a PPARG:RXRA element with ASCOM, into the existing message.

R-HSA-9859196 puts PLIN2 among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 14671211 and
listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human promoter, and both ligands. Bildirici 2003 (PMID
14671211, J Clin Endocrinol Metab) found adipophilin, the PLIN2
product, expressed in human villous trophoblasts and rising during
differentiation of cultured primary term human trophoblasts; exposure
to the PPARgamma ligand troglitazone gave a concentration-dependent
increase in adipophilin expression, the RXR ligand LG268 gave a
similar increase, and ligand-activated PPARgamma and RXR stimulated
the transcriptional activity of the adipophilin promoter. So the
promoter response is measured in human cells, and either receptor's
ligand suffices, which is the same discrete-ligand picture that
l07_pparg_coactivator carries for coactivator choice. The cell type is
trophoblast rather than adipocyte, and no occupancy, element position
or fold change is taken. The element here carries no ligand condition
of its own, for the reason set out in l07_fabp4_pparg: ligand reaches
every PPARgamma element through the shared pair.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild, twice over. Call the PPARgamma target
factory of l04_acsl1_pparg with the PLIN2 label and the existing
message, so the element, the PPARgamma2:RXRalpha occupancy of
l04_pparg_rxra, the one held KMT2D or KMT2C WRAD complex standing for
the ASCOM core, the single productive state and its weight keep the
ACSL1 form and rates: 0.001 U element weight, 1/(U T) entry and 0.5/T
escape for the pair, 1/(U T) capture and 0.5/T release for one
assembled complex, and the MNT completion weight per element holding
ASCOM. This gene already has a PPARalpha element: l04_plin2_ppara
built one through the parallel PPARalpha factory of l04_apoa5_ppara,
with the message, its decay, the translation into free PLIN2, that
protein's 2 T loss and its sharing policy all owned there. The output
here joins that same message, exactly as the PPARgamma element at
ACSL1 joins the PPARalpha message in l04_acsl1_pparg, so the two
receptor inputs add on one transcript and share one translation and
one decay, with no second owner for any of them.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA, ELOVL5, FABP4, LPIN1, LPL, PDK4, PLIN1 and ACSL1 elements and
the ELOVL3 cohort of l10_pparg, and holds one assembled KMT2D or KMT2C
complex away from enhancer H3K4 methylation. Through the shared
message it then raises free PLIN2, which coats droplet
triacylglycerol in l04_plin2_ppara, is phosphorylated on the droplet
by CHKA in l05_plin2_chka so that the coat leaves and the stored lipid
becomes accessible to PNPLA2, and is handed by HSPA8 to LAMP2A for
chaperone-mediated autophagy in l09_plin2. So a PPARgamma2 pulse now
sets how much of the droplet is covered, and therefore how much stored
lipid is exposed to lipolysis, through a protein whose supply this cell
previously attributed to PPARalpha alone.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so this element adds
nothing in the generic baseline and the PPARalpha arm is unchanged.
Compare a PPARgamma2 pulse at low and high assembled KMT2D at matched
PPARalpha input, and follow the shared message, free and coated PLIN2,
accessible droplet lipid, and the pair and WRAD complexes the other
elements lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l04_acsl1_pparg as ascom, l04_plin2_ppara as target

# Element, pair occupancy, held ASCOM core, both outputs and the one
# policy on the occupied element come from the ACSL1 factory with the
# PLIN2 label. Passing the existing message keeps its declaration,
# start, decay and translation with their owner, l04_plin2_ppara.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, _ = ascom.ascom_message("plin2", message=target.message)
