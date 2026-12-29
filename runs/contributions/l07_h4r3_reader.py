"""Conditional H4R3me2s docking competes for the common DNMT3A pool.

R-HSA-5212679 and PMID 19234465 support recruitment in a human
erythroid context. Zhang et al., Nucleic Acids Res 2010, Supplementary
Fig S2 did not detect ADD binding to H4R3me2s peptides. Default off.
Treat capture as effective local association that could require other
partners. Do not infer direct ADD specificity or catalytic activation.
Only the symmetric product of the existing COPRS branch is eligible.

Compare association 0 and 1/(U T) with the same COPRS pulse and K36me2
input. Follow K36-bound DNMT3A and hemimethylated dyads from that
separate cohort. Assume mutually exclusive location during residence.
A contact retains one H4R3me2s and one DNMT3A and returns both unchanged.
No new H4 sites, SAM transfer or independent DNMT3A birth or loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_coprs import symmetric
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kdm4a import a
from runs.nuclear_inventory import cell, nucleus


class R3Contact(NucleosomeContact):
    source = "PMID 19234465. Conditional capture only. Borrow common reader residence of 2 T."


bound = cell.stock(nucleus, "h4r3me2s_dnmt3a", U)
contact = R3Contact(reader=a, free=symmetric, bound=bound, association=0 / (U * T))
parts: tuple[Component, ...] = (contact,)
start: dict[Stock, Quantity] = {bound: 0 * U}
