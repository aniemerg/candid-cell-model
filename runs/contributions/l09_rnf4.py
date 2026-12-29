"""P78317 row 347944, polySUMO binding. PMID 24656128 supports
substrate-induced RNF4 dimerization. DOI 10.1038/ncb1716 supports
ubiquitin-dependent disposal of polySUMO clients. Use an already
polySUMO-modified PML pulse only. Do not classify single SUMO1
conjugates as competent substrates. Include one conjugated SUMO
chain equivalent in each PML state, including discarded products.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SumoRecognition(Component):
    source = (
        "Assume two RNF4 monomers recruited per client in one effective "
        "step. Use l09_btrc unit encounter, 2 T residence and one charged "
        "donor package per commitment, unresolved Ub chain length. "
        "Assume rapid dimer dissociation when substrate leaves."
    )
    monomer: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=assembly * client * monomer * monomer,
                 per_cycle=[move(1, client, dimer), spend(2, monomer)])
    unbind = cycle(rate=release * dimer,
                   per_cycle=[move(1, dimer, client), form(2, monomer)])
    tag = cycle(rate=transfer * dimer * donor,
                per_cycle=[move(1, dimer, tagged), spend(1, donor), form(2, monomer)],
                publish_extent=True)


free = cell.stock(nucleus, "free_rnf4", U)
client = cell.stock(nucleus, "polysumo_pml", U)
active = cell.stock(nucleus, "rnf4_dimer_polysumo_pml", U)
tagged = cell.stock(nucleus, "ub_polysumo_pml", U)
occupied = cell.stock(nucleus, "proteasome_pml", U)
products = cell.stock(nucleus, "pml_peptide_equivalents", U)
route = SumoRecognition(monomer=free, client=client, dimer=active, donor=nuclear_donor, tagged=tagged)
parts: tuple[Component, ...] = (
    route, Access(pool=free).named("rnf4_access"), Access(pool=active).named("rnf4_dimer_access"),
    # The polySUMO client is also edited by SENP5 in l05_senp5. One policy, owned here.
    Access(pool=client).named("polysumo_pml_access"),
    synthesis(free, 0.1 * U / T, source="Assume replacement supporting 1 U monomer."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime and bound protection."),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_pml"),
    Process(bound=occupied, free=nuclear_slots, products=products).named("process_pml"),
)
# Compare nuclear donor and slot availability at different client loads.
# Free + twice active counts RNF4. Occupied also holds one nuclear slot.
start: dict[Stock, Quantity] = {
    free: 1 * U, client: 0 * U, active: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
