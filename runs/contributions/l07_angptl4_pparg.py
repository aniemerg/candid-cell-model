"""ANGPTL4 from a PPARG:RXRA element with ASCOM, into the secretory route.

R-HSA-9859121 puts ANGPTL4 among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 27110487 and
listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human and direct. Mandard 2004 (PMID 15190076, J Biol Chem)
identified a functional PPAR response element within intron 3 of the
ANGPTL4 (FIAF) gene by transactivation, chromatin immunoprecipitation
and gel shift, and found ANGPTL4 mRNA raised by PPARgamma and
PPARbeta/delta agonists in mouse and human adipocytes. The element is
intronic, so the single responsive element modeled here stands for the
whole responsive locus rather than a proximal promoter; the Reactome
name says promoter. No occupancy, elongation rate or fold change for
the PPARgamma arm is taken from it.

Measured, human, context. The event's own reference, Barquissau 2016
(PMID 27110487, Mol Metab), profiled human multipotent adipose-derived
stem cells differentiated to white adipocytes and then given a
PPARgamma or PPARalpha agonist, by microarray and RT-qPCR with
confirmation in primary human preadipocytes. It supplies the adipocyte
context for a PPAR-responsive set; nothing element-specific for
ANGPTL4 was read from it.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the ANGPTL4 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

What another component sees, and why this matters most here. The
ANGPTL4 ER cargo of l05_cangptl4 had no source at all: it started at
zero and nothing produced it, so the whole ANGPTL4 route stood idle
without a hand-set pulse. Translation here supplies it, with signal
peptide recognition and translocation lumped into completion as
elsewhere in this cell, and the existing route then carries the chain
on: COPII budding against the shared carrier capacity of l11_copii,
Golgi transit and surface delivery, one PCSK6 cut per chain by the
shared convertase of l02_pcsk6, then the C-terminal fragment into
CDH11 junction release and cytosolic CTNNB1 in l05_cdh11_release, and
the N-terminal fragment into unfolding of accessible LPL in l02_lpl,
which lowers triolein hydrolysis and the free oleate it feeds to
l08_fatp4. So a PPARgamma2 pulse now reaches both lipolytic control
and adherens junction state. The element also draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2 and ACSL1
elements and the ELOVL3 cohort of l10_pparg, and holds one assembled
KMT2D or KMT2C complex away from enhancer H3K4 methylation. The
message draws the shared ribosome pool.

Flagged for the owner of the cleavage step, not changed here. Mandard
2004 detected only native, uncleaved ANGPTL4 in human white adipose
tissue and in human SGBS adipocytes, while the truncated form came
from human liver and from differentiating mouse 3T3-L1 adipocytes. The
one cleavage per secreted chain in l05_cangptl4 therefore reads as a
hepatocyte-like limit; in the adipocyte context this element belongs
to, the intact chain would dominate and the fragment yield would be
far lower. That is a fraction nobody has set, not a zero.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so the branch is silent
in the generic baseline. Compare a PPARgamma2 pulse at low and high
assembled KMT2D, and follow the message, ER cargo, surface chain, both
fragments, accessible LPL and the pair and WRAD complexes the other
elements lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_acsl1_pparg as ascom, l05_cangptl4 as route, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the ANGPTL4 label.
promoter, amounts, message = ascom.ascom_message("angptl4")
engaged = cell.stock(cytosol, "angptl4_ribosomes", U)
# The message is drawn only by its decay and the ER cargo only by COPII
# budding in l05_cangptl4, so neither needs a policy. That cargo keeps
# its one declaration and start with its owner; this file adds the
# source it never had.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=route.er).named("l07_translate_angptl4"),
)
# No ribosomes engaged at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U}
