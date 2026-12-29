"""Recruit RPAP2 with the Ser7 mark and let it take the Ser5 marks off, which
is what makes the two CTD cohorts in this cell act on each other.

Reactome R-HSA-6810235 "RPAP2 binds RNA polymerase II phosphorylated at
serine-7 residues of heptad repeats in the C-terminal domain" (human
release 99, in R-HSA-6807505 RNA polymerase II transcribes snRNA genes).

Measured context. PMID 22137580 (Egloff et al., Mol Cell 2012) is the
mechanism and the title says it: Ser7 phosphorylation of the CTD recruits
the RPAP2 Ser5 phosphatase to snRNA genes, so the mark is the recruitment
signal and Ser5 removal is what the recruited enzyme does. PMID 24997600
(Ni et al., Nat Struct Mol Biol 2014) and PMID 22231121 (Ni et al.,
Transcription 2011) show RPRD1A and RPRD1B acting as CTD scaffolds for
Ser5 dephosphorylation and controlling the promoter-region phosphorylation
state, so the real geometry has a scaffold between the mark and the
phosphatase. Neither reports a kcat, a Km or an occupancy, so the enzyme
amount and both rates here are assumed or borrowed.

What this closes. l04b_cdk7_ser5 writes the Ser5 cohort with the TFIIH
kinase module and clears it only at the polymerase recycle rate, with a
note that the Ser5 phosphatases had no stock. l04b_cdk7_ser7 writes the
Ser7 cohort and names RPAP2 as unknown rather than zero. This file is the
enzyme those two were waiting for: RPAP2 docks on a Ser7-marked tail,
holding one mark and one enzyme, and the docked form removes Ser5 marks
from the same productive cohort, returning each phosphate to the shared
pool. So the two marks the same kinase writes are no longer independent:
more Ser7 means more recruited phosphatase and a shorter Ser5 lifetime,
which is the regulatory point of having two marks on one tail.

What another component sees. The Ser5 cohort is read by the capping
enzyme contact of l04b_rngtt_cap and, through the independent-marks
estimate, by the SCAF4 and SCAF8 readers in l04_scaf8, so removing Ser5
marks lowers capping enzyme docking and shifts the DNAJC12 end choice. The
Ser7 cohort is also read by the Integrator double-mark contact of
l04b_cdk7_ser7, so RPAP2 and Integrator compete for the same marked tails.
Both cohorts already carry their one allocation policy with their
declarations, so none is added here.

Material and the catalyst. One phosphate per Ser5 mark removed goes to the
shared cytosolic pool of l10_nak, the same pool the Ser5 and Ser7
clearance steps use, and the enzyme is returned at every removal: it is
read as the catalyst of the docked form and never consumed. The docked
state holds one Ser7 mark, which returns to the free cohort when the
enzyme leaves, so no mark is destroyed by docking.

What is left out. RPRD1A and RPRD1B have no stock in this cell, so the
scaffold step of PMID 24997600 is absorbed into the direct contact here,
which is the one effective shortcut in this module and the obvious thing
to replace. Water is buffered, as it is for every hydrolysis here. The
snRNA gene specificity of PMID 22137580 is not reproduced, for the reason
l04b_cdk7_ser7 records: this cell has no snRNA gene cohort and the marks
are shared pools, so the recruitment is written on the whole cohort. RPAP2
is supplied at zero by default, with one supply and one loss owned here,
because no abundance for it is available; with none supplied the Ser5
cohort behaves exactly as before.

Supply RPAP2 and compare the Ser5 and Ser7 cohorts, capped nascent ends,
the docked Integrator and the SCAF readers against a run without it.
Illustrative, not a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l04b_cdk7_ser5 import labelled as ser5
from runs.contributions.l04b_cdk7_ser7 import labelled as ser7
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rpap2Recruitment(Component):
    source = (
        "PMID 22137580 for Ser7-dependent recruitment of RPAP2. Assume "
        "one enzyme per marked tail with the 1/(U T) contact and 2 T "
        "residence used for the other nuclear enzyme contacts here, and "
        "removal of Ser5 marks at 1/(U T) by the docked form, the scale "
        "the capping enzyme transfer uses. The RPRD1A and RPRD1B scaffold "
        "step is absorbed into the contact; water is buffered."
    )
    enzyme: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * enzyme * seven,
                 per_cycle=[spend(1, enzyme), move(1, seven, docked)], publish_extent=True)
    undock = cycle(rate=escape * docked,
                   per_cycle=[move(1, docked, seven), form(1, enzyme)])
    erase = cycle(rate=removal * docked * five,
                  per_cycle=[spend(1, five), form(1, phosphate)], publish_extent=True)


rpap2 = cell.stock(nucleus, "available_rpap2", U)
docked = cell.stock(nucleus, "rpap2_ser7p_ctd", U)
# Both CTD cohorts and the phosphate pool keep the one policy each
# published with their owners. Free RPAP2 is drawn by docking and by its
# own loss and the docked state by escape and by every removal, so both
# policies sit here with their declarations.
parts: tuple[Component, ...] = (
    Rpap2Recruitment(enzyme=rpap2, seven=ser7, docked=docked, five=ser5,
                     phosphate=phosphate_c).named("l04b_rpap2_ser7_recruitment"),
    p.Access(pool=rpap2).named("l04b_available_rpap2_access"),
    p.Access(pool=docked).named("l04b_rpap2_ser7p_access"),
    synthesis(rpap2, 0 * U / T, source=(
        "Optional nuclear RPAP2 input, zero by default: no abundance for it is "
        "available and its gene is not modelled, which this supply absorbs.")),
    degradation(rpap2, 0.1 / T, source="Borrow the 10 T active nuclear enzyme lifetime used here."),
)
start: dict[Stock, Quantity] = {rpap2: 0 * U, docked: 0 * U}
