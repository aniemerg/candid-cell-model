"""R-HSA-9865630. PMID 31851937 in vitro disulfide reduction
supports COA6 as an alternative reductant for COX2. Select that client
and retain the existing SCO1 cycle. Use the same exposed COX20-bound
COX2 and the same dithiol product as SCO2. Do not duplicate insertion.
At fixed reducing pairs compare COX20 release and module delivery.
Each dithiol requires one pair and each completed CuA two Cu(I)-SCO1
units before implicit oxidation-state equilibration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_sco2 import exposed, ready, reducing, spent
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoaSixRelay(Component):
    source = (
        "Assume one exchangeable disulfide per IMS COA6. Share the "
        "anonymous reducing-pair input without assigning the upstream "
        "reductase. Borrow unit-input 1 T encounters from SCO2."
    )
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    regeneration = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=regeneration * donor * oxidized,
                 per_cycle=[move(1, donor, spent), move(1, oxidized, reduced)])
    reduce = cycle(rate=delivery * client * reduced,
                   per_cycle=[move(1, reduced, oxidized), move(1, client, product)], publish_extent=True)


ox = cell.stock(matrix, "ims_coa6_oxidized", U)
red = cell.stock(matrix, "ims_coa6_reduced", U)
parts: tuple[Component, ...] = (
    CoaSixRelay(oxidized=ox, reduced=red, donor=reducing, spent=spent, client=exposed, product=ready),
    Access(pool=reducing).named("cua_reducing_pair_access"),
    Access(pool=ox).named("coa6_oxidized_access"),
    Access(pool=red).named("coa6_reduced_access"),
    synthesis(ox, 0 * U / T, source="Optional mature IMS delivery in oxidized state."),
    degradation(ox, 0.05 / T, source="Borrow SCO2 20 T lifetime."),
    degradation(red, 0.05 / T, source="Same lifetime, retire bound reducing equivalent."),
)
start: dict[Stock, Quantity] = {ox: 0 * U, red: 0 * U}
