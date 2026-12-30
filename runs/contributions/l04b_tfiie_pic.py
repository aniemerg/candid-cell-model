"""Make TFIIE a second completion requirement on the same pre-initiation
scaffolds that TFIIF completes, so two factors can each be the scarce one.

Reactome R-HSA-75095 "Binding of TFIIE to the growing preinitiation
complex" (human release 99, in R-HSA-73779 RNA Polymerase II Transcription
Pre-Initiation And Promoter Opening). The event's one reference, PMID
8946909 (Orphanides, Lagrange and Reinberg, Genes Dev 1996), is the review
of the general transcription factors from which Reactome takes the
assembly order; it is a review, so it supports the order and the
requirement, not any rate, and every constant here is borrowed.

What exists and what this adds. l04_mediator_pic holds the finite
pre-initiation scaffold pool and l07_tfiif already treats one factor as a
completion requirement on it: a cohort of scaffolds missing GTF2F1 waits
until free TFIIF completes them, which is what makes TFIIF competence
limit the upstream supply of scaffolds. TFIIE had no representation at
all. This file gives it the same standing with its own cohort: scaffolds
missing GTF2E2 wait for free TFIIE, and completion returns them to the one
competent scaffold pool. The two requirements are independent cohorts on
one pool, not a chain, because PMID 8946909 orders TFIIE after TFIIF but
this cell does not resolve partial complexes well enough to carry that
order honestly; treating them as two separate waiting cohorts is the
coarser, stated choice.

Which free partner becomes limiting, and who sees it. Whichever factor is
scarcer. Free TFIIE is declared here with one supply and one loss, both
optional and zero by default, so a run that supplies a GTF2E2-missing
cohort without supplying the factor simply holds those scaffolds back,
exactly as the TFIIF cohort does. Every scaffold held here is a scaffold
unavailable to Mediator docking and to the initiation flux that the whole
cell's transcription draws on, so the downstream effect is the Pol II
completion share every promoter in this cell competes for.

Abundance. The queue gives primary human hepatocyte copy numbers for
GTF2E2 (1.14e4 per cell, Niu et al., PMID 35579278) alongside GTF2F1
(2.01e4) and the Pol II subunits. They are not converted: turning copies
into U needs a ploidy, a nuclear volume and an active fraction this cell
has not fixed, and the TFIIF arm leaves its own factor at an optional zero
for the same reason. The ratio is the part worth keeping, and it says
TFIIE is the less abundant of the two, which is the reason to let it limit
at all.

What is left out. GTF2E1, the alpha subunit, is not separated: the factor
here is one effective TFIIE unit per scaffold, as the TFIIF arm uses one
GTF2F1 per GTF2F2-containing set. TFIIE's role in recruiting and
stimulating TFIIH, and the promoter opening that follows, are not modelled
here; the Ser5 marking that TFIIH's kinase module performs is in
l04b_cdk7_ser5 and is not coupled to this step, which is the obvious next
connection once partial complexes carry their subunits explicitly.

Supply a GTF2E2-missing cohort and compare competent scaffolds, docked
Mediator and the shared Pol II completion share with and without free
TFIIE. Illustrative, not a prediction. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l04_mediator_pic import scaffold
from runs.contributions.l07_tfiif import TfiifCompletion
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TfiieCompletion(TfiifCompletion):
    source = (
        "P29084, R-HSA-75095 and PMID 8946909 for TFIIE entering the "
        "growing complex. Borrow the l07_tfiif completion geometry "
        "unchanged: closed structural cohorts and irreversible completion "
        "at the 1/(U T) unit-input scale. One effective TFIIE per scaffold."
    )


gtf2e2 = cell.stock(nucleus, "available_gtf2e2", U)
partial = cell.stock(nucleus, "pic_scaffolds_missing_gtf2e2", U)
# The competent scaffold pool keeps its one policy with l04_mediator_pic.
# Free TFIIE is drawn by completion and by its own loss, so its policy
# sits here; the waiting cohort has a single draw.
parts: tuple[Component, ...] = (
    TfiieCompletion(alpha=gtf2e2, incomplete=partial,
                    competent=scaffold).named("l04b_tfiie_pic_completion"),
    Access(pool=gtf2e2).named("l04b_available_gtf2e2_access"),
    synthesis(gtf2e2, 0 * U / T, source=(
        "Optional nuclear TFIIE input, zero by default, as l07_tfiif leaves "
        "GTF2F1. The hepatocyte copy number is recorded in the module note "
        "and deliberately not converted to U.")),
    degradation(gtf2e2, 0.1 / T, source="Borrow the 10 T free nuclear factor lifetime used here."),
)
start: dict[Stock, Quantity] = {gtf2e2: 0 * U, partial: 0 * U}


# GTF2E2 (UniProt P29084, GO:0016251) supplies the nucleus pool read by TfiieCompletion.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GTF2E2", gtf2e2, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
