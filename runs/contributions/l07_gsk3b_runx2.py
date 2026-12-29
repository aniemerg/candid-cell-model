"""R-HSA-9008480. Nuclear GSK3B puts the inhibitory mark on RUNX2.

Measured. Kugimiya 2007 (PMID 17786208, heterozygous GSK-3beta-
deficient mice and lithium chloride) shows that halving GSK-3beta
increases bone formation through enhanced RUNX2 transcriptional
activity, and attributes that to suppressing an inhibitory
phosphorylation at a specific site on RUNX2. The cleidocranial
dysplasia of Runx2 heterozygotes was significantly rescued either by
GSK-3beta insufficiency or by oral lithium chloride, a selective
GSK-3beta inhibitor. So the sign is measured in two directions, and
the conclusion is that GSK-3beta attenuates RUNX2.

Not measured here: which residue carries the mark, since the
abstract only says a specific site; any rate or stoichiometry;
whether a priming phosphorylation is needed, as GSK3 substrates
usually require; and which phosphatase removes it.

What is new. The cell holds a nuclear free GSK3B pool (declared in
l02_frat1, policy in l08_frat2) that FRAT1 and FRAT2 shuttle out of
the nucleus toward the FBXO17 clearance route, and it explicitly had
no catalysis for that kinase. It also holds nuclear RUNX2 (declared
in l09_runx2_skp2, where SKP2 clears it) feeding the SMAD1-SMAD4
pair of l04_runx2_smad1, the SP7 pair of l05_sp7, the HEY1 hold of
l04_runx2_hey1 and the BGLAP and COL1A1 promoters of
l04_bglap_runx2_rb1 and l04_col1a1_runx2_rb1. Nothing connected the
two. Here the kinase acts: one nuclear GSK3B converts one unmodified
nuclear RUNX2 into an inhibitory phospho form, spending one ATP for
one ADP and keeping the kinase.

What changes, and who sees it. The phospho form is a separate pool,
so every one of the partner and promoter routes above sees less
unmodified RUNX2 to work with, and SKP2 has less to tag. The mark is
therefore read as withdrawing RUNX2 from its activities rather than
as changing any one of their rates, which is the most that the
evidence, an activity measurement in mice, supports. Going the other
way, the FRAT1 and FRAT2 shuttles now have a RUNX2 consequence: every
GSK3B they export is one that is not marking RUNX2, which is the
same direction as the lithium chloride and heterozygote results.
The transfer also debits the shared adenylate pool.

Borrowed. The l06_cdh1_ck2 tail transfer, 1/(U T) at unit kinase
with a 1 U ATP half response, as l07_gata2 borrows it for the AKT2
mark on GATA2, with the shared l10_exchange adenylate pool that
l06_creb1 also uses for a nuclear mark. The 10 T free-factor
lifetime for the marked form.

Assumed. One phosphate per RUNX2 and one marked form, standing for
whichever specific site the paper means. The marked form is not
returned to the unmodified pool, since no phosphatase is assigned
here; instead it carries a first-order loss at the same 10 T scale,
so the mark is effectively terminal within a pulse. That is an upper
bound on how long inhibition lasts and the first thing to replace if
a phosphatase is added. Priming by another kinase is unknown here,
not zero; without it this file treats unmodified RUNX2 as directly
competent for GSK3B. Whether the marked form is still a SKP2
substrate is not addressed by the evidence, and here it is not, which
makes the mark protective against clearance as well as inhibitory.

Conditional on an osteogenic nucleus with the kinase present: nuclear
GSK3B, nuclear RUNX2 and ATP all start where their own modules put
them, so nothing is marked by default. Compare unmodified and marked
RUNX2, the SMAD1-SMAD4 and SP7 pairs and BGLAP and COL1A1 output at
fixed RUNX2 with high and low nuclear GSK3B, and again with and
without a FRAT1 pulse, which is this cell's version of the lithium
experiment. Count one RUNX2 and one phosphate in each marked unit and
one ADP per transfer. The kinase is retained at every transfer.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_frat1 import kinase
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Runx2Inhibition(CadherinTailTransfer):
    source = (
        "R-HSA-9008480, PMID 17786208: GSK-3beta places an inhibitory "
        "phosphorylation on RUNX2 at a specific site and halving the kinase "
        "raises RUNX2 activity. One phosphate per RUNX2, kinase retained. "
        "Borrow the l06_cdh1_ck2 transfer, 1/(U T) at unit kinase with a 1 U "
        "ATP half response, as l07_gata2 does for the AKT2 mark on GATA2. No "
        "rate is reported for this pair."
    )


marked = cell.stock(nucleus, "runx2_gsk3b_inhibitory_phospho", U)
# Nuclear GSK3B keeps its one policy in l08_frat2, nuclear RUNX2 its one in
# l09_runx2_skp2, and the adenylate pool its own with l10_exchange. The one
# stock declared here is spent by its loss alone, so it takes no policy.
parts: tuple[Component, ...] = (
    Runx2Inhibition(kinase=kinase, before=runx2, after=marked,
                    atp=atp_c, adp=adp_c).named("l07b_runx2_gsk3b_mark"),
    degradation(marked, 0.1 / T,
                source="Borrow the 10 T free-factor lifetime; no phosphatase is assigned."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
