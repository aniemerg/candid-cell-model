"""Feed EMC8 and EMC9 assembly from a finite MMGT1 message pulse.
Compare OST-B client delivery at fixed WNK1 and EMC2 with no initial
membrane allotment. One MMGT1 per new allotment and per insertase
derived from it. Include engaged complexes and subsequent idle losses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_emc_assembly import membrane
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EmcFiveEntry(Component):
    source = (
        "Q8N4V1 MMGT1/EMC5. Human EMC PDB 7ADO, core stability "
        "doi:10.1096/fj.202302266R. One EMC5 with an allotment of "
        "EMC1,3,4,6,7,10 feeds l06_emc_assembly. This accounts for "
        "stoichiometry without asserting isolated intermediates or "
        "a unique assembly order. Assume rapid targeting with 1 T "
        "insertion and unit encounter as for EMC2 handoff. Existing "
        "bulk replacement is independent of this additional cohort."
    )
    chain: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    insertion = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    target = flow(source=chain, target=inserted, rate=insertion * chain)
    contribute = cycle(rate=association * inserted * partners,
                       per_cycle=[move(1, inserted, membrane), spend(1, partners)], publish_extent=True)


message, inactive, engaged, chain, inserted, partners = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "mmgt1_mrna", "inactive_mmgt1_mrna", "mmgt1_ribosomes", "nascent_mmgt1",
        "er_free_emc5", "er_emc1_3_4_6_7_10_allotments",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("mmgt1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_mmgt1"),
    EmcFiveEntry(chain=chain, inserted=inserted, partners=partners, membrane=membrane),
    Access(pool=inserted).named("emc5_assembly_or_loss"),
    degradation(inserted, 0.2 / T, source="Borrow exposed EMC2 lifetime of 5 T for unassembled EMC5."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
