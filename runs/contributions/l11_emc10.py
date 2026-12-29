"""Complete the membrane allotment used for the EMC5 pulse.

Supply EMC1/3/4/6/7 sets and EMC5 with paired EMC2/8. Vary membrane
EMC10 transcript and compare insertion upstream of OST-B. Count one
EMC10 through allotment, membrane set, assembled and busy insertases.
Only track the added full-composition cohort over background turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_mmgt1 import partners
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CompleteAllotment(Component):
    source = (
        "Q5UCC4-1 chain I in human EMC nanodiscs PDB 7ADO. "
        "Include membrane EMC10 once in a complete complex. "
        "PMC8423448 HeLa client dependence cautions against requiring "
        "EMC10 for all insertion. This inventory groups subunits without "
        "implying a stable intermediate or ordered binding. Assume rapid "
        "targeting and glycan maturation within the EMC5 1 T insertion "
        "scale and 1/T capture at 1 U partner sets."
    )
    chain: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    targeting = parameter(1 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    mature = flow(source=chain, target=ready, rate=targeting * chain)
    allocate = cycle(rate=pairing * ready * sets,
                     per_cycle=[move(1, ready, complete), spend(1, sets)], publish_extent=True)


message, inactive, engaged, chain, ready, sets = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "emc10_membrane_mrna", "inactive_emc10_membrane_mrna", "emc10_membrane_ribosomes",
        "nascent_membrane_emc10", "er_free_emc10", "er_emc1_3_4_6_7_allotments",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("emc10_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_emc10"),
    CompleteAllotment(chain=chain, ready=ready, sets=sets, complete=partners),
    Access(pool=ready).named("emc10_assembly_or_loss"),
    degradation(ready, 0.2 / T, source="Assume exposed EMC5 mean lifetime of 5 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
