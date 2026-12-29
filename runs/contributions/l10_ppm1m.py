"""In a short Rab12-GTP pulse, increasing accessible PPM1M restores
free Rab12 for the TFRC diversion branch. Track GDP-bound, GTP-bound
and marked GTP-bound Rab12 together. One ATP gives ADP and one mark,
which returns as Pi. No guanine nucleotide exchange during marking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_lrrk2 import enzyme as lrrk2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dennd3 import active as rab12
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabTwelveReset(Component):
    source = (
        "Q96MI6. PMC11957146 supports PPM1M preference for LRRK2-marked "
        "Rab12. Assume a membrane-accessible cytosolic fraction only "
        "in this scenario. Limit to GTP-loaded substrate, provisionally "
        "holding the marked cohort outside normal effector and hydrolysis "
        "routes. Use the Rab8A transfer scale and equal unit reset hazard. "
        "Water and divalent cofactor buffered."
    )
    kinase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * free * atp,
                 per_cycle=[move(1, free, held), move(1, atp, adp)], publish_extent=True)
    recover = cycle(rate=hydrolysis * enzyme * held,
                    per_cycle=[move(1, held, free), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "rab_accessible_ppm1m", U)
held = cell.stock(cytosol, "phosphoserine_rab12_gtp", U)
route = RabTwelveReset(kinase=lrrk2, enzyme=active, free=rab12, held=held,
                       atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=rab12).named("rab12_gtp_access"),
    synthesis(active, 0 * U / T, source="Conditional Rab-accessible pulse only."),
    degradation(active, 0.1 / T, source="Borrow illustrative LRRK2 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}
