"""Write the Ser7 mark with the same TFIIH kinase module, and let the
Integrator scaffold this cell assembles read the double mark it completes.

Reactome R-HSA-6810233 "CDK7 phosphorylates serine-5 and serine-7 of
heptad repeats in C-terminal domain of RNA polymerase II at snRNA
promoter" (human release 99, in R-HSA-6807505 RNA polymerase II
transcribes snRNA genes). The Ser5 half is l04b_cdk7_ser5; this file is
the Ser7 half and what reads it.

Measured context. PMID 19667075 (Glover-Cutter et al., Mol Cell Biol
2009) shows the TFIIH-associated CDK7 kinase phosphorylating CTD Ser7
residues, which is why the same module pool writes both marks here. PMID
18079403 (Egloff et al., Science 2007) shows Ser7 is specifically
required for snRNA gene expression, and PMID 14701755 (Jacobs et al., Mol
Cell Biol 2004) ties the CTD to U2 snRNA transcription and 3' processing.
PMID 20457598 (Egloff et al., J Biol Chem 2010) is the one that makes
this connectable: the Integrator complex recognises a new double mark on
the CTD, so Ser7 is not an inert label but the half of a two-mark surface
that recruits a complex this cell already builds. None of the four gives
a rate, an affinity or an occupancy, so every constant is borrowed.

Model, and what it inherits. The mark is a label cohort on the productive
polymerase, as the Ser5 and the CDK13 Ser2 cohorts are: U counts labels,
a mark neither copies nor spends a polymerase. Writing takes one ATP from
the shared pool and clearing returns one phosphate, the same accounting
and the same compartment approximation recorded in l04b_cdk7_ser5, and
the kinase is the TFIIH module pool declared there, read and retained.
The rate class is that module's, reused unchanged, because Glover-Cutter
et al. report the same kinase on both residues and no relative rate.

What reads the changed form. Free Integrator scaffold, the
backbone-and-shoulder assembly of l04_ints1, docks on tails that carry
both the Ser7 mark and the CDK13 Ser2 mark, counted with the same
independent-marks estimate l04b_cdk7_ser5 defines and l04_scaf8 now uses.
One scaffold is held per docked tail and returned on release, so nothing
is consumed and the scaffold is the limiting partner: while it sits here
it is not available for INTS11 docking in l04_ints11 or for its own
disassembly, so snRNA 3' end cleavage downstream sees less free complex.
The scaffold gains its one allocation policy with its declaration in
l04_ints1 for the draw this adds, which it needed for the INTS11 draw
already. The label cohort declared here is drawn by clearance and by
docking, so its policy sits here.

What is left out, and it is the point of the event. Reactome places this
reaction at snRNA promoters specifically, and this cell has no snRNA gene
cohort and no promoter identity at all: the K4 marks, the polymerase and
these CTD labels are shared pools, so the mark is written on the whole
productive cohort rather than on a gene class. That is the honest
limitation here, and it means the Ser7-dependent snRNA selectivity of
PMID 18079403 is not reproduced: what is reproduced is the kinase, the
material, the double mark and the competition for Integrator. The RPAP2
phosphatase that removes Ser5 at these genes, the snRNA 3' box and the U2
processing of PMID 14701755 all stay with their own owners or remain
unrepresented, unknown rather than zero.

Compare a CDK7 pulse at fixed CDK13 and follow the Ser7 cohort, the
docked Integrator, free scaffold and the SCAF reader occupancy that draws
on the same Ser2 cohort. Illustrative, not a prediction. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l09_turnover as p
from runs.contributions.l04_ints1 import scaffold
from runs.contributions.l04b_cdk7_ser5 import CtdSerFive, cak, dual_marked
from runs.contributions.l07_cdk13 import labelled as ser2
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class CtdSerSeven(CtdSerFive):
    source = (
        "PMID 19667075 for the TFIIH-associated CDK7 kinase on CTD Ser7. "
        "Reuse the Ser5 arm's scales unchanged: 0.5/(U T) at unit kinase, "
        "every productive polymerase eligible, first order in ATP as a "
        "lumped low-donor term, clearance at the polymerase recycle rate. "
        "No relative rate between the two residues is reported."
    )


class IntegratorRecognition(Component):
    source = (
        "PMID 20457598 for Integrator recognising a double CTD mark. "
        "Assume one scaffold per doubly marked tail, with the 1/(U T) "
        "contact and 2 T residence used for the other nuclear complex "
        "contacts here, and the independent-marks estimate of the doubly "
        "marked cohort. No affinity for either single mark is taken, so "
        "no single-mark binding is modelled."
    )
    complex_: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(
        rate=binding * complex_ * dual_marked.of(two, seven, productive),
        per_cycle=[spend(1, complex_), move(1, seven, docked)], publish_extent=True,
    )
    undock = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, seven), form(1, complex_)])


labelled = cell.stock(nucleus, "productive_ctd_cdk7_ser7p", U)
docked = cell.stock(nucleus, "integrator_double_mark_ctd", U)
# The TFIIH kinase module, the adenylates, the phosphate pool, the Ser2
# cohort and the productive polymerase keep the one policy each published
# with their owners, and the Integrator scaffold gains its own with its
# declaration in l04_ints1. The Ser7 cohort is drawn by clearance and by
# docking, so its policy sits here; only release draws the docked state.
parts: tuple[Component, ...] = (
    CtdSerSeven(kinase=cak, productive=ac.productive, labelled=labelled,
                atp=atp_c, adp=adp_c, pi=phosphate_c).named("l04b_ctd_ser7_marking"),
    IntegratorRecognition(complex_=scaffold, seven=labelled, two=ser2, productive=ac.productive,
                          docked=docked).named("l04b_integrator_double_mark"),
    p.Access(pool=labelled).named("l04b_ctd_ser7p_access"),
)
start: dict[Stock, Quantity] = {labelled: 0 * U, docked: 0 * U}
