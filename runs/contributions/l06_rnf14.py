"""Q92616 GO:0170011, PMID 36638793. Track an explicitly identified
eEF1A-obstructed stalled cohort only. Never infer it from occupancy,
normal elongation or generic stalls. Transfer recognition logic from
human stall assays without estimating endogenous incidence. Compare
GCN2 availability and free proteasomes at matched presplitting stalls.
One GCN1 remains on each recognized complex until factor transfer.
Track one eEF1A through digestion and leave the marked 80S with its
nascent chain pending, without assigning a ZNF598 mark or rescue route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_rnf25 import active as rnf25
from runs.contributions.l12_gcn1 import gcn1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OccludedFactor(Component):
    source = (
        "Assume RNF25 marking of eS31 precedes sensor capture and "
        "RNF14 tagging of eEF1A. Order illustrative. One charged "
        "package per target, as in NKD2, no chain length assigned. "
        "Lump factor extraction into commitment. Assume unit encounters "
        "per T, allowing GCN1 escape with 1 T residence."
    )
    stalled: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    prime = cycle(rate=transfer * first * stalled * donor,
                  per_cycle=[move(1, stalled, marked), spend(1, donor)])
    bind = cycle(rate=encounter * sensor * marked,
                 per_cycle=[move(1, marked, recognized), spend(1, sensor)])
    escape = cycle(rate=off * recognized, per_cycle=[move(1, recognized, marked), form(1, sensor)])
    tag = cycle(rate=transfer * second * recognized * donor,
                per_cycle=[move(1, recognized, pending), spend(1, donor), form(1, sensor),
                           form(1, client)], publish_extent=True)


stalled, marked, recognized, active, pending, client, occupied, products = (
    cell.stock(cytosol, name, U) for name in (
        "stalled_80s_occluded_eef1a", "es31_ub_stalled_eef1a", "gcn1_es31_ub_stalled_eef1a",
        "active_rnf14", "es31_ub_after_eef1a", "tagged_stalled_eef1a",
        "proteasome_stalled_eef1a", "stalled_eef1a_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    OccludedFactor(stalled=stalled, marked=marked, sensor=gcn1, recognized=recognized,
                   first=rnf25, second=active, donor=donor, pending=pending, client=client),
    p.Access(pool=gcn1).named("free_gcn1_access"),
    Delivery(extracted=client, available=p.free, occupied=occupied).named("deliver_stalled_eef1a"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_stalled_eef1a"),
    synthesis(active, 0.1 * U / T, source="Borrow unit RNF25 steady-state input."),
    degradation(active, 0.1 / T, source="Borrow 10 T RNF25 lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, stalled: 0 * U, marked: 0 * U, recognized: 0 * U, pending: 0 * U,
    client: 0 * U, occupied: 0 * U, products: 0 * U,
}
