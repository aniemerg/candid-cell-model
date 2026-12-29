"""A Blnc1 ribonucleoprotein with EBF2 holds the UCP1 enhancer longer.

R-HSA-9844360. PMID 28123941 (mouse and human Blnc1 in brown
adipocyte differentiation, truncation mutants and RNA-protein
interaction assays) found that Blnc1 of both species promotes
thermogenic gene expression through a conserved RNA domain, forms
a ribonucleoprotein with EBF2, and that hnRNPU helps assemble that
complex and raises its transcriptional function. The abstract names
no gene, rate, stoichiometry or fold change.

Add nuclear Blnc1 as an optional RNA pulse for a brown or beige
adipocyte context, with one first-order loss and no source. Its
own induction is left to the sibling events. Assume one RNA per
EBF2, 1/(U T) contact and 2 T residence. Competent hnRNPU is read,
not consumed, and at most doubles assembly, an assumed stand-in for
its reported help. The complex occupies the existing UCP1 enhancer
with twice the residence of EBF2 alone. That factor is an assumed,
replaceable form of the stimulation, since the same template weight
is kept. UCP1 as the target is borrowed from l04_ebf2.

Compare a Blnc1 pulse with none at matched competent EBF2. EBF2 is
the limiting partner in the default, where it starts absent. Free
EBF2 and vacant enhancers left for the plain contact fall. Follow
UCP1 message, inner membrane UCP1 and proton equivalents taken from
the gradient ATP synthase uses. Count one EBF2 and one Blnc1 per
complex, on or off the enhancer. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_ebf2 as u, transcription as tx
from runs.contributions.l04_hnrnpu import free as hnrnpu
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class RnpAssembly(Component):
    source = (
        "PMID 28123941 for membership and hnRNPU help. Assume 1/(U T) contact, "
        "2 T residence and up to twofold faster assembly with a 1 U hnRNPU midpoint."
    )
    factor: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    rnp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=association * factor * rna * (1 + helper / (1 * U + helper)),
                 per_cycle=[spend(1, factor), spend(1, rna), form(1, rnp)], publish_extent=True)
    part = cycle(rate=release * rnp, per_cycle=[spend(1, rnp), form(1, factor), form(1, rna)])


class LncRnaLoss(Component):
    source = "Assume the 0.25/T first step of common message decay for the free nuclear RNA."
    rna: Stock = reads_amount(U)
    turnover = parameter(0.25 / T, nonnegative=True)
    lose = flow(source=rna, target=external("rna_fragments"), rate=turnover * rna)


class RnpOccupancy(u.Ebf2Occupancy):
    source = "Borrow EBF2 recruitment at 1/(U T). Assume 4 T residence, twice that of EBF2 alone."


class RnpTemplate(u.Ucp1Template):
    source = "PMID 28123941 for direction. Same template weight as an EBF2-bound unit."


blnc1, rnp, engaged = states = tuple(cell.stock(nucleus, key, U) for key in (
    "nuclear_blnc1", "ebf2_blnc1_rnp", "ucp1_enhancer_ebf2_blnc1",
))
parts: tuple[Component, ...] = (
    LncRnaLoss(rna=blnc1).named("l07_blnc1_loss"),
    RemodelerAccess(pool=blnc1).named("l07_blnc1_access"),
    RnpAssembly(factor=u.factor, rna=blnc1, helper=hnrnpu, rnp=rnp).named("l07_ebf2_blnc1_assembly"),
    RemodelerAccess(pool=rnp).named("l07_ebf2_blnc1_access"),
    RnpOccupancy(factor=rnp, site=u.site, occupied=engaged,
                 release=0.25 / T).named("l07_ucp1_ebf2_blnc1_occupancy"),
    RnpTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=engaged, message=u.message).named("l07_ucp1_ebf2_blnc1_template"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
