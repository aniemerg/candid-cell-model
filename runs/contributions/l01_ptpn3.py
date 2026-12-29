"""Compare EPS15 availability for tagged CDH1 uptake and SPOPL capture
with equal initial adaptor. Move the tracer amount from client to marked
in the comparison. Count the enzyme complex once in each protein balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ptprt import PaxillinReset
from runs.contributions.l09_spopl import client
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Eps15Reset(PaxillinReset):
    source = (
        "P26045 RHEA:10684, PMID 25263444 human PTPN3 and EPS15. "
        "Transfer the substrate assignment only. Follow a membrane "
        "phosphotyrosine cohort through hydrolysis and rapid handoff "
        "to the existing uncommitted endosomal population. Assume "
        "one phosphate per tracer, buffered water and the same effective "
        "encounter, escape and catalytic times as PTPRT (1 T at unit "
        "inputs). No direct regulation of CDH1 affinity assumed."
    )


active = cell.stock(cytosol, "membrane_active_ptpn3", U)
marked = cell.stock(cytosol, "membrane_eps15_py", U)
bound = cell.stock(cytosol, "ptpn3_eps15_py", U)
parts: tuple[Component, ...] = (
    Eps15Reset(phosphatase=active, substrate=marked, complex_pool=bound,
               mobile=client, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Pulse of membrane-recruited active PTPN3."),
    degradation(active, 0.1 / T, source="Borrow PTPRT 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, bound: 0 * U}
