"""P84550. PMID 17292623 reports Fussel-15 interaction with
SMAD1, SMAD2 and SMAD3 but predominantly BMP antagonism. Select
only the SMAD1 response in a permissive neural context. Model
effective exclusion of CBP from one retained SMAD1-SMAD4 complex.
Direct displacement, affinity for the assembled species and the
stoichiometry of inhibition remain hypotheses. No TGF-beta repression
or independent contact with SMAD4 assigned.

Compare CBP available for histone acetylation at fixed activated
SMAD1 with and without SKOR1. Retention can reduce both CBP
capture and PPM1A access until dissociation. Count one SKOR1,
two SMAD1, four phosphates and one SMAD4 per masked trimer.
Keep SKOR1 conserved over the nuclear occupancy window.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_smad import heterotrimer
from runs.nuclear_inventory import cell, nucleus


class SkorContact(NucleosomeContact):
    source = "Assume 1/(U T) capture and 2 T nuclear residence as for other repressor contacts."


factor = cell.stock(nucleus, "available_skor1", U)
masked = cell.stock(nucleus, "skor1_smad1_smad4", U)
parts: tuple[Component, ...] = (
    SkorContact(reader=factor, free=heterotrimer, bound=masked),
)
start: dict[Stock, Quantity] = {factor: 0 * U, masked: 0 * U}
