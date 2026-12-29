"""Nuclear PI5P competes with chromatin for SAP30L isoform 1.

Q9HAJ7, PMID 19015240 reports direct DNA and monophosphoinositide
binding and reduced chromatin association. Model only competition
in the nucleus during a short pulse. Distinguish accessible nuclear
PI5P from endolysosomal PI5P. No transport law or lipid consumption.
Assume DNA-bound SAP30L can recruit an exchangeable SIN3A complex
at existing eligible sites, as for the ING2 route. Neither the
FAM60A subunit nor the specific H3 residue is established here.

At equal site and SAP30L input vary nuclear lipid. Track the split
between direct and SAP30L-assisted docking, K27 deacetylation and
YEATS4 occupancy. A singly occupied site can delay direct docking.
Count one SAP30L from either contact onward, one eligible site in
each DNA-bound state and one SIN3A unit only after recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l07_sin3a as s
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus, acetylated, unmarked


class SapContact(NucleosomeContact):
    source = "PMID 19015240. Assume equal 1/(U T) encounters and 2 T residence, no measured affinities."


sap, lipid, held, occupied, recruited = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_sap30l_1", "accessible_nuclear_pi5p", "sap30l_pi5p", "sap30l_dna", "sap30l_dna_sin3a",
))
start: dict[Stock, Quantity] = {x: 0 * U for x in states}
parts: tuple[Component, ...] = (
    pt.synthesis(sap, 0 * U / T, source="Optional nuclear SAP30L input."),
    pt.degradation(sap, 0.05 / T, source="Borrow unbound SIN3A lifetime 20 T."),
    SapContact(reader=sap, free=lipid, bound=held).named("sap30l_lipid"),
    SapContact(reader=sap, free=s.eligible, bound=occupied).named("sap30l_docking"),
    SapContact(reader=s.complex_free, free=occupied, bound=recruited).named("sap30l_sin3a"),
    s.Sin3aErasure(active=recruited, marked=acetylated, vacant=unmarked).named("sap30l_erase"),
    *(RemodelerAccess(pool=x).named(f"sap30l_access_{i}") for i, x in enumerate((sap, occupied))),
)
