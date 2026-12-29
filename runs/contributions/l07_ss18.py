"""CoAA availability can limit free SS18 for BRM assembly.

Q15532, PMID 15919756 reports interaction of the shorter native SYT
isoform with full-length CoAA (RBM14), absent for the shorter CoAM
splice product. Reporter synergy motivates a coactivator-associated
state. Resolve only physical allocation. No transfer of the reporter
fold change to a particular endogenous gene. Assume CoAA-bound SS18
is unavailable to join SMARCA2 or PHF10 during contact.

At matched BRM precursor, BICRA core and SS18 pulses vary nuclear
CoAA. Follow mature BRM-ncBAF, ATP-dependent opening, accessible
Pol II loading and ACTB translation through the existing route. Any
change in ACTB is an indirect competition effect. Each pair holds
one of each protein. Include the pair in the existing closed SS18
pulse, protecting CoAA from free loss through dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_np_precursor import ss18
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CoaaBinding(NucleosomeContact):
    source = "PMID 15919756. Match PHF10 encounter 1/(U T) and 2 T residence to isolate competition."


coaa = cell.stock(nucleus, "full_length_rbm14", U)
held = cell.stock(nucleus, "ss18_rbm14", U)
start: dict[Stock, Quantity] = {coaa: 0 * U, held: 0 * U}
parts: tuple[Component, ...] = (
    pt.synthesis(coaa, 0 * U / T, source="Optional nuclear CoAA input."),
    pt.degradation(coaa, 0.05 / T, source="Borrow free BICRA 20 T lifetime."),
    RemodelerAccess(pool=coaa).named("coaa_access"),
    CoaaBinding(reader=coaa, free=ss18, bound=held),
)
