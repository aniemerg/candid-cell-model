"""Cyclin D1 ends the p300-bound, acetylated state of RUNX3.

R-HSA-8952058, with R-HSA-8951951, R-HSA-8951966, R-HSA-8952062 and
R-HSA-8952069 for the states it needs. Order and sites follow the
Reactome summations of PMID 24229708 (Cancer Cell 2013): p300 binds
RUNX3 and acetylates K94 and K171, cyclin D1 binds the acetylated
complex and displaces p300, then recruits HDAC4, which
deacetylates RUNX3. The paper itself was not consulted here. PMID
15138260 reports that acetylation shields RUNX3 from
ubiquitin-dependent loss. Only free RUNX3 meets MDM2 in l09_runx3,
so that holds by construction. CBFB and BRD2 have no stock and stay
implicit in every state, unknown and not zero.

Assume one RUNX3 per p300, cyclin D1 and HDAC4, unit-scale contacts
with 2 T residence, and displacement that p300 does not reverse.
Pool the two acetyl transfers into one completion that charges two
donors. Reactome stops at a RUNX3:cyclin D1:HDAC4 complex. Release
of all three on deacetylation is assumed so the cohort can cycle.
HDAC4 is named as the deacetylase. A contribution from its
associated class I enzyme (l07_hdac4) is not resolved. No rate here
is measured.

Compare nuclear CDK-free cyclin D1 entry off and on at matched
RUNX3, p300 and nuclear acetyl-CoA. Cyclin D1 is the limiting
partner: without it the acetylated complex keeps its p300. Each
displacement returns one p300 to the pool shared with AUTS2 and
TAp63 cofactor use, and holds one cyclin D1 away from AR masking
until HDAC4 resets it. Free RUNX3 for the NOTCH1 coactivator
contact falls while the cohort cycles. Each round moves two acetyl
groups from the shared donor to CoA and releases two acetate.
Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_ccnd1_ar import free as cyclin
from runs.contributions.l07_hdac4 import acetate, scaffold as hdac4
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_k18 import coa, donor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx3 import client as runx3
from runs.nuclear_inventory import cell, nucleus


class Runx3Contact(NucleosomeContact):
    source = "R-HSA-8951951 and R-HSA-8952062. Assume 1/(U T) association and 2 T residence."


class Runx3Acetylation(Component):
    source = (
        "R-HSA-8951966. Borrow the 0.3/(U T) acetyl transfer scale of K18 "
        "writing at 1 U donor for the bound pair. Protons implicit."
    )
    paired: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    write = cycle(rate=activity * paired * donor,
                  per_cycle=[move(1, paired, marked), move(2, donor, coa)], publish_extent=True)


class CyclinDisplacement(Component):
    source = "R-HSA-8952058. Assume 1/(U T) exchange at unit cyclin D1, p300 leaving intact."
    marked: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    swap = cycle(rate=exchange * marked * cyclin,
                 per_cycle=[move(1, marked, displaced), spend(1, cyclin), form(1, coactivator)],
                 publish_extent=True)


class Runx3Reset(Component):
    source = "R-HSA-8952069. Assume 1 T removal of both marks, water buffered, then full release."
    loaded: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    erasure = parameter(1 / T, nonnegative=True)
    erase = cycle(rate=erasure * loaded,
                  per_cycle=[spend(1, loaded), form(1, factor), form(1, cyclin), form(1, enzyme),
                             form(2, acetate)], publish_extent=True)


paired, marked, displaced, loaded = states = tuple(cell.stock(nucleus, key, U) for key in (
    "runx3_ep300", "runx3_k94ac_k171ac_ep300", "runx3_k94ac_k171ac_ccnd1",
    "runx3_k94ac_k171ac_ccnd1_hdac4",
))
parts: tuple[Component, ...] = (
    Runx3Contact(reader=p300, free=runx3, bound=paired).named("l07_runx3_ep300_contact"),
    RemodelerAccess(pool=paired).named("l07_runx3_ep300_access"),
    Runx3Acetylation(paired=paired, marked=marked, donor=donor, coa=coa).named("l07_runx3_acetylation"),
    # Cyclin D1 displacement and the ARF promoter of l07_runx3_arf both
    # draw the acetylated complex. Its one policy sits here with the owner.
    RemodelerAccess(pool=marked).named("l07_runx3_acetyl_ep300_access"),
    CyclinDisplacement(marked=marked, cyclin=cyclin, displaced=displaced,
                       coactivator=p300).named("l07_runx3_ccnd1_swap"),
    Runx3Contact(reader=hdac4, free=displaced, bound=loaded).named("l07_runx3_hdac4_contact"),
    RemodelerAccess(pool=loaded).named("l07_runx3_hdac4_access"),
    Runx3Reset(loaded=loaded, factor=runx3, cyclin=cyclin, enzyme=hdac4,
               acetate=acetate).named("l07_runx3_reset"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
