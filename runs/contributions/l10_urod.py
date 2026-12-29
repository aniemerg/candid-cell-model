"""Cytosolic type III porphyrinogen formation from endogenous ALAD output.

Reactome R-HSA-189406, R-HSA-189488 and R-HSA-189425. Follow four
PBG per tetrapyrrole with HMBS cofactor retained. UROS capture competes
for hydroxymethylbilane with spontaneous type I diversion in l05_uros.
PMID 6822570 human erythrocyte UROD supports sequential removal of four
carboxyl groups. Collapse to completed turnovers of active dimer, excluding
partial intermediates. Stop before mitochondrial uptake. Coproporphyrinogen
remains distinct from oxidized coproporphyrin. The separately supplied
TSPO2 tracer is outside this endogenous balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_alas2 import pbg
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PorphyrinogenAssembly(Component):
    source = (
        "P06132 RHEA:19865. Assume 1/T effective turnover at 1 U enzyme "
        "in substrate units through each dilute step. Buffer protons "
        "and water. Track four nitrogen losses per chain and four "
        "carbon losses per decarboxylated ring."
    )
    synthase: Stock = reads_amount(U)
    cyclase: Stock = reads_amount(U)
    decarboxylase: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    chain_rate = parameter(0.25 / (U * T), nonnegative=True)
    ring_rate = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    join = cycle(
        rate=chain_rate * synthase * monomer,
        per_cycle=[spend(4, monomer), form(1, linear), form(4, ammonia)],
        publish_extent=True,
    )
    # P10746, PMID 18004775 human hydroxymethylbilane Km 0.15 µM
    # motivates saturation only. Assume 1 U midpoint at the old dilute rate.
    close_ring = flow(source=linear, target=ring,
                      rate=ring_rate * cyclase * linear * (1 * U) / (1 * U + linear))
    release = cycle(
        rate=completion * decarboxylase * ring,
        per_cycle=[move(1, ring, product), form(4, co2)],
        publish_extent=True,
    )


hmbs, uros, urod, hmb, uro3, copro3 = (
    cell.stock(cytosol, name, U) for name in (
        "holo_hmbs", "active_uros", "urod_dimer", "hydroxymethylbilane",
        "uroporphyrinogen_iii", "coproporphyrinogen_iii",
    )
)
route = PorphyrinogenAssembly(
    synthase=hmbs, cyclase=uros, decarboxylase=urod, monomer=pbg,
    linear=hmb, ring=uro3, product=copro3, ammonia=ammonium, co2=gas,
)
parts: tuple[Component, ...] = (route, *(
    part for enzyme in (hmbs, uros, urod) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced active assembly at 1 U."),
        degradation(enzyme, 0.1 / T, source="Borrow ALAD 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    hmbs: 1 * U, uros: 1 * U, urod: 1 * U, hmb: 0 * U, uro3: 0 * U, copro3: 0 * U,
}
