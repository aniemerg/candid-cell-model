"""Autoacetylation changes the stability of TFIIB:TFIIF encounters.

Q00403 RHEA:45948, PMID 12931194. Human TFIIB acetylates its own
K238, stabilizing interaction with TFIIF. Represent an additional
partial preinitiation scaffold missing both TFIIB and RAP74, with
RAP30 present. Compare equal TFIIB and RAP74 at 0 and 1 U donor,
relocating 1 U from the initially competent scaffold to this partial
pool. Compare dwell-dependent completion and docked Mediator.
Existing l07_tfiif.partial includes TFIIB and is a separate state.

Track free scaffold precursor, both encounters and completed scaffolds
including docked states. One TFIIB and one RAP74 remain in every
committed unit as in l07_tfiif. Its acetyl history is no longer resolved.
Each transfer spends one acetyl-CoA. No extra catalyst molecule charged.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l04_mediator_pic import scaffold
from runs.contributions.l07_k18 import donor, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tfiif import gtf2f1
from runs.nuclear_inventory import cell, nucleus


class SelfAcetylation(Component):
    source = (
        "Q00403, PMID 12931194. Assay Km 0.117 mM acetyl-CoA maps to "
        "1.17 U at an assumed nuclear scale of 0.1 mM per U. Assume "
        "intramolecular transfer, 1/T maximal rate and buffered protons."
    )
    factor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(1.17 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=activity * factor * substrate / (half + substrate),
        per_cycle=[spend(1, factor), spend(1, substrate), form(1, modified), form(1, product)],
        publish_extent=True,
    )


class InitiationEncounter(Component):
    source = (
        "PMID 12931194. Borrow l07_tfiif assembly scale at unit partners. "
        "Assume twofold longer mean residence upon acetylation, with "
        "equal 1/T commitment to the reusable scaffold for both forms."
    )
    factor: Stock = reads_amount(U)
    rap74: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    commitment = parameter(1 / T, nonnegative=True)
    encounter = cycle(
        rate=association * factor * rap74 * partial,
        per_cycle=[spend(1, factor), spend(1, rap74), spend(1, partial), form(1, held)],
    )
    release = cycle(
        rate=dissociation * held,
        per_cycle=[spend(1, held), form(1, factor), form(1, rap74), form(1, partial)],
    )
    complete = cycle(
        rate=commitment * held, per_cycle=[spend(1, held), form(1, competent)],
        publish_extent=True,
    )


class StabilizedEncounter(InitiationEncounter):
    source = "PMID 12931194. Assume 2 T mean dissociation time for the acetylated encounter."
    dissociation = parameter(0.5 / T, nonnegative=True)
    release = cycle(
        rate=dissociation * InitiationEncounter.held,
        per_cycle=[
            spend(1, InitiationEncounter.held), form(1, InitiationEncounter.factor),
            form(1, InitiationEncounter.rap74), form(1, InitiationEncounter.partial),
        ],
    )


factor = cell.stock(nucleus, "free_gtf2b", U)
modified = cell.stock(nucleus, "gtf2b_k238ac", U)
partial = cell.stock(nucleus, "pic_missing_gtf2b_gtf2f1", U)
held = cell.stock(nucleus, "pic_encounter_gtf2b", U)
stabilized = cell.stock(nucleus, "pic_encounter_gtf2b_ac", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (factor, modified, partial, held, stabilized)}
writer = SelfAcetylation(factor=factor, modified=modified, substrate=donor, product=coa)
parts: tuple[Component, ...] = (
    writer,
    InitiationEncounter(factor=factor, rap74=gtf2f1, partial=partial, held=held, competent=scaffold),
    StabilizedEncounter(factor=modified, rap74=gtf2f1, partial=partial, held=stabilized, competent=scaffold),
    pt.synthesis(factor, 0 * U / T, source="Optional incoming nuclear TFIIB."),
    *(pt.degradation(stock, 0.1 / T, source="Borrow MNT 10 T free lifetime.") for stock in (factor, modified)),
    *(RemodelerAccess(pool=stock).named("tfiib_access_" + label) for label, stock in (
        ("free", factor), ("modified", modified), ("partial", partial),
        ("held", held), ("stabilized", stabilized), ("rap74", gtf2f1),
    )),
)
