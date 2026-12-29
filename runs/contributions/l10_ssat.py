"""Human-GEM MAR06938. Select cytosolic SAT1 P21673 per PMC2518666,
human SSAT kinetic analysis, distinct from the sulfate transporter.
N1-acetylation competes with SMS. Reverse transfer consumes free CoA
and recovers acetyl-CoA, unlike HDAC10 hydrolysis which yields acetate.
Both directions preserve total CoA and the spermidine skeleton. Buffer H+.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l07_hdac10 import n1
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_putrescine import spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpermidineAcetylation(Component):
    source = (
        "PMC2518666 supports forward transfer. Assume shared dimer site "
        "capacity of 1/T and unit substrate scales. Retain Human-GEM reverse "
        "with assumed 0.001 relative coefficient for unfavorable amide to "
        "thioester transfer. Reverse activity in human cells is uncertain."
    )
    sites: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    bias = parameter(0.001, nonnegative=True)
    _capacity = turnover * sites / ((amine + acetylated + 1 * U) * (donor + coa + 1 * U))
    acetylate = cycle(rate=_capacity * amine * donor,
                      per_cycle=[move(1, amine, acetylated), move(1, donor, coa)],
                      publish_extent=True)
    return_acyl = cycle(rate=bias * _capacity * acetylated * coa,
                        per_cycle=[move(1, acetylated, amine), move(1, coa, donor)],
                        publish_extent=True)


active = cell.stock(cytosol, "active_ssat1_sites", U)
reaction = SpermidineAcetylation(sites=active, amine=spermidine, donor=donor, acetylated=n1, coa=coa)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=n1).named('n1_acetylspermidine_access'),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
