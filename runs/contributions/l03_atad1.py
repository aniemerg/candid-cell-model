"""Q8NBU5 RHEA:66168 PMID 24843043, PMC4198051 Fig 4.
Human PEX26 accumulation after ATAD1 depletion motivates a
mitochondrial outer membrane pulse. Assume successful extraction
returns intact PEX26 to the soluble pool. Subsequent protection
by PEX19 versus degradation is a hypothesis, not a fixed fate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_pex19 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OuterMembraneExtraction(Component):
    source = (
        "Count preassembled ATAD1 hexamers facing cytosol. Borrow ATP13A1 "
        "unit ATP midpoint and rate scale. One represented hydrolysis per "
        "release is a lower bound. Buffer Mg, water and protons."
    )
    motor: Stock = reads_amount(U)
    misplaced: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    extract = cycle(rate=k * motor * misplaced * atp / (1 * U + atp),
                    per_cycle=[move(1, misplaced, soluble), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


active = cell.stock(cytosol, "outer_membrane_atad1_hexamer", U)
misplaced = cell.stock(cytosol, "mitochondrial_pex26", U)
# Niu PMID 35579278 EV2 Tab3 row 7382, 548000 total copies per
# primary hepatocyte (median of three), at most ~91333 hexamers.
# Ploidy, partition, active fraction and U scale unresolved.
# Mathieson PMID 29449567 Data 2 row 383, mean 62.003 and
# 61.418 h in nondividing hepatocytes. Local proxy 10 min/T.
loss = 0.693147 / (61.7105 * 6 * T)
parts: tuple[Component, ...] = (
    OuterMembraneExtraction(motor=active, misplaced=misplaced, soluble=client,
                            atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, loss * (1 * U), source="Assume unit assembled motor delivery."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Vary motor at fixed mistargeting pulse without new PEX26 translation.
# Count extracted equivalents in soluble, bound, delivered and disposal pools.
start: dict[Stock, Quantity] = {active: 1 * U, misplaced: 0 * U}
