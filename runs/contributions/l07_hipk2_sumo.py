"""Basal HIPK2–HDAC3 association exchanges with the SAFB1 cohort.

R-HSA-4090284 and PMID 15958389 identify human HIPK2 K25 and
SuPr-1 association. Use the accessible nuclear SENP2 pool as an
isoform proxy (PMC2659178). PMID 22503103 supports constitutive
HDAC3 association with SUMOylated HIPK2 under basal conditions.
Choose the phospho-SMRT-HDAC3 subset. Assume bound HDAC3 is occupied
with this client until release. No kinase reaction or stress response.

At 0.1 U active HDAC3 and fixed SAFB1 compare zero and 0.5 U HIPK2
binding units. Track HDAC3 availability for PP4 and SAFB1. Count
bound as one HIPK2, one HDAC3 unit and one SUMO1. Each edit returns
one mature SUMO1. The client pulse is closed over this binding window.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pp4 import hdac3_p
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_senp import senp2
from runs.nuclear_inventory import cell, nucleus


class Hipk2Transfer(DNMT1Conjugation):
    source = "PMID 15958389. Assume 1/(U T) effective UBC9 transfer as for DNMT1, E3 implicit."


class Hipk2Editing(Sin3aReset):
    source = "PMID 15958389. Borrow SENP1 1/(U T) editing for SuPr-1-accessible K25."


class Hipk2Contact(NucleosomeContact):
    source = "PMID 22503103. Assume SAFB1 1/(U T) capture and 2 T dwell."


hipk2 = cell.stock(nucleus, "hipk2_available_for_sumo1", U)
tagged = cell.stock(nucleus, "sumo1_k25_hipk2", U)
bound = cell.stock(nucleus, "sumo1_hipk2_hdac3", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (hipk2, tagged, bound)}
parts: tuple[Component, ...] = (
    Hipk2Transfer(loaded=charged, spent=free, reader=hipk2, modified=tagged),
    Hipk2Editing(protease=senp2, tagged=tagged, plain=hipk2, sumo=released),
    Hipk2Contact(reader=hdac3_p, free=tagged, bound=bound),
    RemodelerAccess(pool=tagged).named("hipk2_sumo_access"),
)
