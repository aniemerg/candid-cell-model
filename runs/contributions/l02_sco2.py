"""O43819. PMC4586878 reconstitution with a humanized COX II domain
supports Cu(I)-SCO2 reduction before two Cu(I) donations by SCO1.
Use the IMS-facing tail after COX18 orientation. In the resolved
comparison set l03_timm23_sort.copper to zero. Its bulk route and this
COX17-fed route draw on disjoint copper inputs and compete for clients.
No separate supply of exposed chains. COA6 support remains implicit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_cox17 import holo
from runs.contributions.l03_timm23_sort import exposed, competent, cox20
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CuaReduction(Component):
    source = (
        "Assume maintained Cu-SCO2 active units with one finite reducing "
        "pair per disulfide including catalyst regeneration. Leave electron "
        "donor identity open. Borrow one T per unit-input step from COX18 "
        "and allow both loading routes at unit demand. Treat CuA insertion "
        "as concerted and subsequent oxidation state equilibration as rapid."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    reducing: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    protector: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=limit * client, grant=proportional)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=reduction * enzyme * client * reducing,
                   per_cycle=[move(1, client, ready), move(1, reducing, spent)], publish_extent=True)
    insert = cycle(rate=delivery * ready * loaded * loaded,
                   per_cycle=[move(1, ready, product), move(2, loaded, apo), form(1, protector)],
                   publish_extent=True)


active, reducing, spent, ready, apo = (
    cell.stock(matrix, "ims_" + label, U) for label in (
        "active_cu_sco2", "sco2_reducing_pairs", "sco2_spent_pairs",
        "cox20_co2_dithiol", "sco1_apo_dithiol",
    )
)
parts: tuple[Component, ...] = (
    CuaReduction(enzyme=active, client=exposed, reducing=reducing, spent=spent, ready=ready,
                 loaded=holo, apo=apo, product=competent, protector=cox20),
    synthesis(active, 0.05 * U / T, source="Balanced arrival including structural copper at 1 U."),
    degradation(active, 0.05 / T, source="Borrow COX20 20 T lifetime with copper leaving."),
)
# At matched reducing pairs vary COX17 input. Compare COX20 availability.
# Ready still holds one COX20. Two SCO1 copper losses per inserted CuA.
start: dict[Stock, Quantity] = {active: 1 * U, reducing: 0 * U, spent: 0 * U, ready: 0 * U, apo: 0 * U}
