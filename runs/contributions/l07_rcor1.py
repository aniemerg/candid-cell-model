"""Allocate HDAC2 to the existing KDM1A-receptive CoREST remainder.

Q9UKL0, CPX-9065 and PMID 32101746. Borrow the RCOR1 scaffold
architecture from the HDAC1 ternary structure for the existing HDAC2
variant. Resolve one RCOR1 and one HDAC2 per KDM1A-free set. Assume
reversible assembly before FAD-loaded KDM1A capture. Do not count
a second KDM1A loading event. As in the existing exchange module,
resolve deacetylation only for completed assemblies.

With released KDM1A available compare free RCOR1 pulses at fixed
HDAC2. Follow capture versus JADE2 tagging, NuRD assembly and CoREST
remaining for REST or TAL1 recruitment. Include each remainder and
downstream assembly in both scaffold and HDAC2 totals. The prior
remainder-to-released-KDM1A equality applies only when this exchange
is disabled. Vary both free inputs outside preformed CoREST.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_hdac2 import free as hdac2
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_jade2 import eraser
from runs.nuclear_inventory import cell, nucleus


class RcorArm(NucleosomeContact):
    source = "Match MTA1-HDAC2 association 1/(U T) and 2 T unoccupied residence."


rcor1 = cell.stock(nucleus, "free_rcor1", U)
start: dict[Stock, Quantity] = {rcor1: 0 * U}
parts: tuple[Component, ...] = (
    pt.synthesis(rcor1, 0 * U / T, source="Optional nuclear RCOR1 pulse."),
    pt.degradation(rcor1, 0.05 / T, source="Assume 20 T free lifetime as for NuRD subunits."),
    RcorArm(reader=rcor1, free=hdac2, bound=eraser),
    RemodelerAccess(pool=rcor1).named("rcor1_access"),
    RemodelerAccess(pool=eraser).named("rcor1_hdac2_access"),
)
