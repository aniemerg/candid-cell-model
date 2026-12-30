"""Q9BQD7 RHEA:54192 PMID 31213526. Human FAM173A modifies ANT2
and ANT3. Follow newly inserted ANT3, assuming an accessible matrix
face. A respiration phenotype does not establish a specific transport
coefficient. Keep the same exchange and loss for both states.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l03_ant3 as ant
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class ANTMark(Component):
    source = (
        "Count complete trimethylations, with three equal waits at "
        "0.5/(U² T) as for CSKMT. Assume rapid occupancy and no "
        "release of partial marks. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (6 * U * U * T), nonnegative=True)
    modify = cycle(rate=activity * enzyme * bare * donor,
                   per_cycle=[move(1, bare, marked), move(3, donor, spent)], publish_extent=True)


active = cell.stock(matrix, "active_antkmt", U)
marked = cell.stock(matrix, "inserted_ant3_trimethyl", U)
route = ANTMark(enzyme=active, bare=ant.active, marked=marked, donor=sam, spent=sah)
exchange = ant.ANT3Exchange(carrier=marked, drive=ant.ref.gradient, inside_atp=ant.ref.atp_m,
                            outside_adp=ant.ref.adp_c, inside_adp=ant.ref.adp_m,
                            outside_atp=ant.ref.atp_c).named("trimethyl_ant3_exchange")
# ANTKMT (UniProt Q9BQD7, RHEA:54192) supplies the matrix pool read by ANTMark.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ANTKMT", active, 0.05 * U / T,
    source='Assume unit competent writer supply balance.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, exchange, Access(pool=ant.active).named("unmarked_ant3_access"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow CSKMT lifetime of 20 T."),
    degradation(marked, ant.loss, source="Retain ANT3 hepatocyte turnover approximation."),
)
# Compare CSKMT methylation at fixed SAM input. New SAH equals
# three times marking extent. Sum exchange over both ANT3 states.
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}
start.update(expression_birth.start)
