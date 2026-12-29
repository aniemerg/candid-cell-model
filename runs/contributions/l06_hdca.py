"""MAR12254. Optional UGT2A1-expressing cohort with an accessible
hyodeoxycholate pulse. Track acyl and ether glucuronides separately.
Compare CDCA-24G and bilirubin use at fixed SLC35D1 input. Each
conjugate consumes one luminal donor and releases one UDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_bilirubin import lumen, udp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HdcaConjugation(Component):
    source = (
        "PMC3815633 Table 1 recombinant human UGT2A1 Vmax for HDCA "
        "24G and 6G respectively 805.1 and 45.1 pmol/min/mg protein. "
        "Use their ratio at assumed equal affinities. Borrow ER 1 U "
        "donor midpoint and 1/T major turnover from l05_cdca24. "
        "Assume unit acid midpoint, rapid ER access, buffered H+."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    ether: Stock = reads_amount(U)
    turnover = parameter(1/T, nonnegative=True)
    minor = parameter((45.1/805.1)/T, nonnegative=True)
    _rate = turnover * enzyme * acid / (1*U + acid) * donor / (1*U + donor)
    esterify = cycle(rate=_rate, per_cycle=[move(1, acid, acyl), move(1, donor, spent)],
                     publish_extent=True)
    conjugate = cycle(rate=minor * enzyme * acid / (1*U + acid) * donor / (1*U + donor), per_cycle=[move(1, acid, ether), move(1, donor, spent)],
                      publish_extent=True)


active, hdca, acyl, ether = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "er_active_ugt2a1", "hyodeoxycholate", "er_hdca_24_glucuronide", "er_hdca_6_glucuronide",
))
parts: tuple[Component, ...] = (
    HdcaConjugation(enzyme=active, acid=hdca, donor=lumen, spent=udp, acyl=acyl, ether=ether),
    Access(pool=hdca).named("cytosolic_hdca_access"),
    synthesis(active, 0 * U/T, source="Conditional ER UGT2A1 delivery."),
    degradation(active, 0.1/T, source="Borrow UGT1A3 active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
