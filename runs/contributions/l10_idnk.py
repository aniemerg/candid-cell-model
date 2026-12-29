"""A gluconate pulse bypasses the first oxidative pentose reaction.

Compare PGD throughput and RPIA input at matched ATP across IDNK
amounts. One ATP phosphate enters each C6 acid. Only subsequent PGD
produces NADPH along this route. Keep the ER H6PD product separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pgls import gluconate as six_pg
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GluconateEntry(Component):
    source = (
        "Q5T6J7 isoform 1 RHEA:19433. PMID 24896608 Fig 2 and Table 1 "
        "human dimer, varying free gluconate and ATP. Assign 106 and "
        "344 micromolar apparent Km respectively at 100 micromolar/U. "
        "The packet's 6-phosphogluconate label denotes the measured "
        "product, not a forward substrate. Assume independent saturation, "
        "1/T maximal turnover per active site and buffered Mg and protons."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # MAR04476. Assume the 850:1 phosphorylation bias used in
    # l10_rbks_reverse (Garrett & Grisham §19.3 eq 19.4, 25 C)
    # for another primary alcohol. Product half scales match
    # substrates provisionally. At fixed pH the net request vanishes
    # at [6PG][ADP]/([gluconate][ATP]) = bias before allocation.
    bias = parameter(850, within=(0.001, 1e7))
    _capacity = turnover * enzyme / ((3.44 * U + atp + adp) * (1.06 * U + acid + product))
    reverse = cycle(rate=_capacity * product * adp / bias,
                    per_cycle=[move(1, product, acid), move(1, adp, atp)], publish_extent=True)
    phosphorylate = cycle(rate=_capacity * atp * acid,
                          per_cycle=[move(1, acid, product), move(1, atp, adp)],
                          publish_extent=True)


active = cell.stock(cytosol, "active_idnk_sites", U)
acid = cell.stock(cytosol, "d_gluconate", U)
reaction = GluconateEntry(enzyme=active, acid=acid, product=six_pg, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=six_pg).named("cytosolic_six_pg_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady one U assembled sites."),
    degradation(active, 0.05 / T, source="Borrow SHPK mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, acid: 0 * U}
