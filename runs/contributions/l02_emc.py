"""Insertion precedes access to the shared post-translational OST-B route.

R03 Q15006 rows 428327–28 (IMP) assign a contribution to insertase
activity. Count EMC2-containing assemblies. PMID 29242231 supports
EMC-dependent insertion for a subset of tail-anchored proteins in vitro
and in cells. Consider only clients with an accessible terminal acceptor
after insertion. Assigning them to OST-B is a hypothesis, motivated by
terminal-site processing (PMID 23530066), not a universal property.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_ost import other
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TailInsertion(Component):
    source = (
        "PMID 29242231. Start with delivery-ready cytosolic clients. "
        "One occupied insertase holds one chain. Insertion makes the "
        "luminal site available at the cytosol-indexed ER boundary. "
        "Assume productive release in 1 T and matched capture hazard at "
        "1 U free EMC. No alternate targeting or misinsertion in this pulse."
    )
    available: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    # Reserve no priority between turnover and engagement.
    access = share(available, capacity=limit * available, grant=proportional)
    capture = cycle(
        rate=association * client * available,
        per_cycle=[spend(1, client), spend(1, available), form(1, engaged)],
    )
    insert = cycle(
        rate=insertion * engaged,
        per_cycle=[spend(1, engaged), form(1, available), form(1, inserted)],
        publish_extent=True,
    )


available = cell.stock(cytosol, "er_emc2_insertase_available", U)
client = cell.stock(cytosol, "tail_anchor_ready", U)
engaged = cell.stock(cytosol, "er_emc2_tail_anchor", U)
entry = TailInsertion(available=available, client=client, engaged=engaged, inserted=other)
supply = synthesis(available, 0.1 * U / T, source="Effective assembly balancing idle loss at 1 U.")
loss = degradation(available, 0.1 / T, source="Illustrative 10 T lifetime, occupied assemblies protected.")
parts: tuple[Component, ...] = (entry, supply, loss)
# Compare glycan transfer at matched positive client and mature donor pulses
# with or without insertion. Ready + engaged + insert extent counts all clients.
start: dict[Stock, Quantity] = {available: 1 * U, client: 0 * U, engaged: 0 * U}
