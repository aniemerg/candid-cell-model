"""Dock the mRNA capping enzyme on Ser5-phosphorylated CTD tails and let
that contact, not a rate constant, be what makes guanylyl transfer run.

Reactome R-HSA-77069 "RNA Polymerase II CTD (phosphorylated) binds to CE"
(human release 99, in R-HSA-77075 RNA Pol II CTD phosphorylation and
interaction with CE), the step after the Ser5 marking of R-HSA-77071 that
l04b_cdk7_ser5 writes.

Measured context. PMID 10198643 (Ho and Shuman, Mol Cell 1999) is the
primary measurement and it separates binding from catalysis: mammalian
guanylyltransferase binds synthetic CTD heptad peptides carrying
phosphoserine at either position 2 or position 5, but only the Ser5-PO4
peptides stimulate it, by raising the enzyme's affinity for GTP and the
yield of the covalent enzyme-GMP intermediate, while a Ser2-PO4 peptide
has no effect on activity; stimulation grows with the number of
Ser5-phosphorylated heptads. The Reactome event's own reference, PMID
24354960 (Gonatopoulos-Pournatzis and Cowling, Biochem J 2014), is a
review of the cap-binding complex that reads the finished 7mG cap rather
than of this contact, so it is recorded here as context and sets nothing.
Neither source gives an absolute kcat, a Kd for the tail or an enzyme
abundance, so those three are assumed or borrowed.

How the measurement shapes the equation. The docked state is Ser5P only:
transfer runs off the docked complex and the GTP term is saturable with a
low half-saturation, which is how the measured affinity enhancement is
expressed here rather than as a larger rate constant. The unproductive
Ser2P contact is a known omission: the Ser2P cohort belongs to l07_cdk13
and binding there would hold enzyme without capping, which is worth
adding once someone owns a joint cohort. The methyltransferase RNMT, the
triphosphatase step and the cap-binding complex have no stocks here and
are unknown, not zero, so `capped_nascent_ends` counts GpppN ends, not
7mG caps.

Material. One GTP from the shared pool of l10_cyclase becomes one
pyrophosphate in the shared pool of l05_dtd1 and one guanylate carried on
a capped end, so the guanylate is accounted for in the product rather
than vanishing. The enzyme is held while docked and returned intact at
transfer: none is consumed. The nucleotide pools are cytosolic, standing
in for nuclear pools this cell does not have, and they are drawn without
a new allocation policy, as every other nucleotide debit here is.

What another component sees. A docked tail leaves the free Ser5P cohort
until the enzyme lets go or finishes, so capping enzyme competes with the
dual-mark estimate that the SCAF4 and SCAF8 readers of l04_scaf8 use:
more capping enzyme means fewer countable Ser5P tails, lower SCAF
occupancy and a shift in the DNAJC12 proximal and distal end counts. It
also delays the clearance of those marks, since a docked tail cannot be
cleared at the polymerase recycle rate until it returns. That is the
whole point of putting the contact in as a state instead of folding it
into one rate.

Compare a capping enzyme pulse at fixed CDK7 and CDK13, following
rngtt_ser5p_ctd, productive_ctd_cdk7_ser5p, scaf8_dual_ctd, the DNAJC12
end counts, capped_nascent_ends and the shared GTP pool. Illustrative,
not a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l04b_cdk7_ser5 import labelled
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CapEnzymeContact(Component):
    source = (
        "PMID 10198643. Assume one guanylyltransferase per Ser5P tail, "
        "1/(U T) docking at unit enzyme and 2 T escape, the scales used "
        "for the other nuclear enzyme contacts here. Transfer at 1/T on "
        "the docked complex with a 0.1 U half-saturating GTP term, which "
        "stands for the measured Ser5P-dependent affinity enhancement; "
        "the absolute values are assumed. Chain of events after guanylyl "
        "transfer, including methylation, is not represented."
    )
    enzyme: Stock = reads_amount(U)
    tails: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    waste: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    half = parameter(0.1 * U, nonnegative=True)
    dock = cycle(rate=docking * enzyme * tails,
                 per_cycle=[move(1, tails, docked), spend(1, enzyme)], publish_extent=True)
    undock = cycle(rate=escape * docked,
                   per_cycle=[move(1, docked, tails), form(1, enzyme)])
    cap = cycle(
        rate=transfer * docked * donor / (half + donor),
        per_cycle=[move(1, docked, tails), form(1, enzyme), spend(1, donor),
                   form(1, waste), form(1, capped)], publish_extent=True,
    )


enzyme, docked, capped = (cell.stock(nucleus, key, U) for key in (
    "available_rngtt", "rngtt_ser5p_ctd", "capped_nascent_ends",
))
# The Ser5P cohort gains its policy with its declaration in
# l04b_cdk7_ser5 for the draw this adds. The nucleotide pools keep the
# buffered treatment every other debit here uses. Free enzyme is drawn by
# docking and by its own loss and the docked state by escape and
# transfer, so both policies are published here with them.
parts: tuple[Component, ...] = (
    CapEnzymeContact(enzyme=enzyme, tails=labelled, docked=docked, donor=gtp,
                     waste=ppi, capped=capped).named("l04b_rngtt_ser5p_contact"),
    Access(pool=enzyme).named("l04b_available_rngtt_access"),
    Access(pool=docked).named("l04b_rngtt_ser5p_access"),
    pt.synthesis(enzyme, 0 * U / T, source=(
        "Optional nuclear capping enzyme input. Zero by default: no abundance "
        "for RNGTT in this cell is available, so the route is silent until supplied.")),
    pt.degradation(enzyme, 0.1 / T, source="Borrow the 10 T active nuclear enzyme lifetime used here."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, docked: 0 * U, capped: 0 * U}
