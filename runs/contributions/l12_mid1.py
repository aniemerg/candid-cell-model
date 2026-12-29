"""O15344, cytosolic MID1. PMID 23740247 supports direct alpha4
(IGBP1) engagement and ubiquitination. Stop at the first transfer,
before possible chain extension. PMC4231658 supports UbcH5 compatibility
on a different MID1 client. Transfer that E2 choice to alpha4 as an
assumption. Do not infer loss of the nuclear PP2A core.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Alpha4Transfer(Component):
    source = (
        "Assume active microtubule-associated ligase with rapid client "
        "engagement. Borrow PEX5L recruitment of a precharged ubiquitin "
        "package and UBE2D capacity. At unit inputs choose 1 T capture "
        "and 1 T catalytic transfer. Return discharged E2, retaining "
        "the ligase and leaving the first adduct available for processing."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charge = parameter(1 / (U * U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=charge * carrier * package * ligase * client,
                 per_cycle=[move(1, carrier, waiting), spend(1, package)])
    write = cycle(rate=transfer * waiting * ligase * client,
                  per_cycle=[move(1, waiting, carrier), move(1, client, product)], publish_extent=True)


active = cell.stock(cytosol, "active_mid1", U)
alpha4 = cell.stock(cytosol, "available_igbp1", U)
waiting = cell.stock(cytosol, "mid1_eligible_ube2d_ub", U)
product = cell.stock(cytosol, "monoubiquitinated_igbp1", U)
reaction = Alpha4Transfer(ligase=active, client=alpha4, carrier=e2, package=donor,
                          waiting=waiting, product=product)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Conditional pulse of assembled MID1."),
    degradation(active, 0.1 / T, source="Borrow 10 T free E2 replacement timescale."),
)
# Count waiting as one E2 plus one ubiquitin, product as one ubiquitin.
# Compare PEX5L tagging at equal alpha4 with varying ligase.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, alpha4, waiting, product)}
