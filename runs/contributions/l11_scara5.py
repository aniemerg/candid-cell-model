"""Non-transferrin iron in an optional SCARA5-positive cell.

Pulse extracellular L-rich ferritin with one two-Fe tracer load per
shell as in l01_iron. Add extracellular, occupied and internalized
shells twice to that elemental balance. Recovery bypasses cytosolic
NCOA4 capture, then competes for mitochondrial import and storage.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ferritin import iron
from runs.contributions.l11_msr1 import Scavenging
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FerritinCapture(Scavenging):
    source = (
        "R-HSA-2187266, PMID 19154717 Scara5-dependent ferritin uptake "
        "in mouse kidney development. Assume conserved uptake of L-rich "
        "cages, one site per cage. Reuse MSR1 reversible capture and "
        "effective receptor return over 2 T. The inherited ester output "
        "port here tracks an internalized intact ferritin load."
    )


class LoadRecovery(Component):
    source = (
        "PMID 19154717 iron delivery. Lump acidic processing, reduction "
        "and export into a 2 T mean delay matching uptake. Assume complete "
        "recovery at low load and no return of intact shell."
    )
    internal: Stock = reads_amount(U)
    labile: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    recover = flow(source=internal, target=labile, rate=release * internal, publish_total=True)


outside = cell.stock(cytosol, "outside_l_rich_ferritin", U)
free = cell.stock(cytosol, "surface_scara5", U)
bound = cell.stock(cytosol, "scara5_l_rich_ferritin", U)
internal = cell.stock(lysosome, "internalized_l_rich_ferritin", U)
capture = FerritinCapture(particle=outside, receptor=free, bound=bound, ester=internal)
recovery = LoadRecovery(internal=internal, labile=iron)
parts: tuple[Component, ...] = (capture, recovery)
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, free, bound, internal)}
