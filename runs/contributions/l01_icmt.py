"""ER prenylated termini and PE methylation compete for SAM.

Compare PEMT completion with and without a 1 U exposed prenylcysteine
pulse. Each terminal ester costs one SAM, produces one SAH and retains
one protein. No upstream prenylation or downstream trafficking assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TerminalEsterification(Component):
    source = (
        "O60725 rows 59430/59449, RHEA:21672. ER cytosolic face, rapid "
        "SAM exchange as in PEMT. doi:10.1186/1471-2091-5-19, recombinant "
        "human ICMT BFC apparent Km 2.1 µM and competitive SAH Ki 3.5 µM "
        "vs SAM. Borrow for a generic terminal cohort at assumed 1 µM/U. "
        "Use a rapid equilibrium SAM-first approximation with assumed "
        "1 U donor scale and 1/T limiting turnover per site. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    kd = parameter(1 * U)
    km = parameter(2.1 * U)
    ki = parameter(3.5 * U)
    _loaded = donor * acceptor
    _weight = kd * km * (1 + spent / ki) + donor * km + _loaded
    transfer = cycle(
        rate=maximum * enzyme * _loaded / _weight,
        per_cycle=[move(1, donor, spent), move(1, acceptor, ester)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_icmt", U)
termini = cell.stock(cytosol, "er_exposed_prenylcysteine_termini", U)
esters = cell.stock(cytosol, "er_prenylcysteine_methyl_esters", U)
reaction = TerminalEsterification(enzyme=active, acceptor=termini, ester=esters, donor=sam, spent=sah)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.02 * U / T, source="Assume unit steady ER insertion cohort."),
    degradation(active, 0.02 / T, source="Borrow illustrative 50 T PEMT lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, termini: 0 * U, esters: 0 * U}
