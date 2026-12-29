"""R-HSA-9008476 and R-HSA-9008480. GSK3B binds and marks RUNX2.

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

The complex is explicit (R-HSA-9008476, the companion event on the
same paper, added with the same change). The kinase and its
substrate are resolved in two steps rather than one effective rate:
free GSK3B and free RUNX2 form a complex, and the complex then
spends one ATP to release marked RUNX2 and the kinase. Nothing is
absorbed into a Michaelis form, so free GSK3B is genuinely limiting
while it is holding substrate.

What changes, and who sees it. Two free partners fall. Free GSK3B:
while it is in the complex it cannot be exported by FRAT1 or FRAT2
toward the FBXO17 route, and it cannot take another RUNX2. Free
RUNX2: both the bound and the marked state are out of reach of the
SMAD1-SMAD4 pair, the SP7 pair, the HEY1 hold, the BGLAP and COL1A1
promoters and SKP2 tagging, so inhibition starts at capture rather
than waiting for the phosphate. The mark is therefore read as
withdrawing RUNX2 from its activities rather than as changing any
one of their rates, which is the most that the evidence, an activity
measurement in mice, supports. Going the other way, the FRAT1 and
FRAT2 shuttles now have a RUNX2 consequence: every GSK3B they export
is one that is not marking RUNX2, the same direction as the lithium
chloride and heterozygote results. The transfer debits the shared
adenylate pool.

Borrowed. The l07_esbaf45 1/(U T) capture and 2 T residence for the
kinase-substrate complex, which is this cell's standard pairing
scale; no constant is reported for GSK3B with RUNX2. The l06_cdh1_ck2
tail transfer rate, 1/(U T) at unit complex with a 1 U ATP half
response, as l07_gata2 borrows it for the AKT2 mark on GATA2, with
the shared l10_exchange adenylate pool that l06_creb1 also uses for a
nuclear mark. The 10 T free-factor lifetime for the marked form.

Assumed. One GSK3B per RUNX2 in the complex, released intact on
either dissociation or transfer. One phosphate per RUNX2 and one
marked form, standing for whichever specific site the paper means.
Capture is reversible, so a bound RUNX2 can escape unmarked; nothing
in the evidence separates productive from unproductive binding. The
marked form is not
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
them, so nothing is captured or marked by default. Compare free,
bound and marked RUNX2, free GSK3B, the SMAD1-SMAD4 and SP7 pairs and
BGLAP and COL1A1 output at fixed RUNX2 with high and low nuclear
GSK3B, and again with and without a FRAT1 pulse, which is this cell's
version of the lithium experiment. Count one RUNX2 and one GSK3B in
each bound unit, one RUNX2 and one phosphate in each marked unit, and
one ADP per transfer. The kinase is returned on both dissociation and
transfer. Implemented and parsed only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l02_frat1 import kinase
from runs.contributions.l06_cdh1_ck2 import atp_c, adp_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Runx2Capture(BAF45Binding):
    source = (
        "R-HSA-9008476, PMID 17786208: RUNX2 binds GSK3B. One kinase per "
        "substrate, reversible, both returned on dissociation. Borrow the "
        "l07_esbaf45 1/(U T) capture and 2 T residence; no constant is "
        "reported for this pair."
    )


class Runx2Inhibition(Component):
    source = (
        "R-HSA-9008480, PMID 17786208: GSK-3beta places an inhibitory "
        "phosphorylation on RUNX2 at a specific site, and halving the kinase "
        "raises RUNX2 activity. One phosphate per bound RUNX2, with the "
        "kinase released intact. Borrow the l06_cdh1_ck2 transfer rate, "
        "1/(U T) at unit complex with a 1 U ATP half response, as l07_gata2 "
        "does for the AKT2 mark on GATA2. No rate is reported for this pair."
    )
    complex_: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * complex_ * atp / (1 * U + atp),
        per_cycle=[spend(1, complex_), form(1, product), form(1, enzyme), move(1, atp, adp)],
        publish_extent=True,
    )


bound, marked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "runx2_gsk3b", "runx2_gsk3b_inhibitory_phospho",
))
# Nuclear GSK3B keeps its one policy in l08_frat2, nuclear RUNX2 its one in
# l09_runx2_skp2, and the adenylate pool its own with l10_exchange. Of the
# two stocks declared here the complex has two spenders, dissociation and
# transfer, so it takes a policy; the marked form is spent by its loss alone.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bound).named("l07b_runx2_gsk3b_complex_access"),
    Runx2Capture(scaffold=kinase, partner=runx2, assembled=bound).named("l07b_runx2_gsk3b_capture"),
    Runx2Inhibition(complex_=bound, enzyme=kinase, product=marked,
                    atp=atp_c, adp=adp_c).named("l07b_runx2_gsk3b_mark"),
    degradation(marked, 0.1 / T,
                source="Borrow the 10 T free-factor lifetime; no phosphatase is assigned."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
