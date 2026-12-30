"""Allocate SMARCC1 homodimers to BRD9-containing ncBAF.

R-HSA-9932443, PMID 30343899 and 10.1016/j.bbrc.2024.151238.
Choose SMARCD1 and BICRA. Fragment reconstitution supports BICRA,
BRD9 and SMARCA4 contacts but does not set native binding order.
Assume BRD9 capture follows BICRA. Use the same SMARCA4:ACTB:ACTL6A:
BCL7:SS18 module as l07_esbaf_motor, excluding partners committed to
other branches. Count two C1 from dimer onward. At 12900 total C1
per primary hepatocyte (PMID 35579278), 6450 is a ceiling before
other allocations, not a nuclear copy estimate. No hours to T mapping.

Redistribute 0.5 U prebuilt GBAF to 0.5 U motor, BICRA, BRD9 and
D1 and 1 U C1. Compare limiting C2 competition for C1. Follow GBAF
restoration, accessible chromatin and ARID2 capture on the other
scaffold. Default to negligible final dissociation. Existing GBAF
owns intact supply and loss. Its other motor exchange routes retain
the complementary core implicitly until return. No free actin added.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_pbaf import RemodelerAccess, gbaf
from runs.contributions.l07_smarcc import c1, d1, CoreStep
from runs.nuclear_inventory import cell, nucleus


class SmarccPair(Component):
    source = "PMID 30343899. Assume symmetric pair scale as for E47, combinatorial factor in rate."
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=association * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    split = cycle(rate=release * pair, per_cycle=[spend(1, pair), form(2, chain)])


class NcBafStep(CoreStep):
    source = "R-HSA-9932443. Borrow heterodimer branch 1/(U T) encounter and 2 T residence."


dimer, trimer, bicra, brd9, paired, core, motor = (
    cell.stock(nucleus, key, U) for key in (
        "smarcc1_homodimer", "smarcc1_homodimer_smarcd1", "free_bicra", "free_brd9",
        "smarcc1_homodimer_smarcd1_bicra", "ncbaf_bicra_brd9_core", "smarca4_actb_actl6a_bcl7_ss18",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dimer, trimer, bicra, brd9, paired, core, motor)}
parts: tuple[Component, ...] = (
    SmarccPair(chain=c1, pair=dimer),
    NcBafStep(scaffold=dimer, partner=d1, assembled=trimer).named("c1_homodimer_d1"),
    NcBafStep(scaffold=trimer, partner=bicra, assembled=paired).named("ncbaf_bicra"),
    NcBafStep(scaffold=paired, partner=brd9, assembled=core).named("ncbaf_brd9"),
    NcBafStep(scaffold=core, partner=motor, assembled=gbaf, release=0 / T).named("ncbaf_motor"),
    *(RemodelerAccess(pool=s).named("ncbaf_access_" + s.key.replace(".", "_"))
      for s in (dimer, trimer, bicra, brd9, paired, core, motor)),
    *(p for s in (bicra, brd9, motor) for p in (
        pt.synthesis(s, 0 * U / T, source="Optional subunits outside the intact GBAF input."),
        pt.degradation(s, 0.05 / T, source="Borrow 20 T GBAF lifetime while unassembled."),
    )),
)


# BICRA (UniProt Q9NZM4, GO:0140537) supplies the nucleus pool read by NcBafStep.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "BICRA", bicra, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# BRD9 (UniProt Q9H8M2) supplies the nucleus pool read by NcBafStep.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_brd9 = expression_sources.replace_supply(
    parts, "BRD9", brd9, route="nuclear", existing_message=True,
)
parts = expression_birth_brd9.parts
start.update(expression_birth_brd9.start)
