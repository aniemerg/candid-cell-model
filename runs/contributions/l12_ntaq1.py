"""Q96HA8 GO:0070773 RHEA:50680, PMID 19560421. Follow only
accessible N-terminal glutamine on cytosolic proteins. PMC10115844,
ATE1 structural and tRNA binding studies, supports transfer of the
charged arginine to the newly exposed glutamyl terminus. Stop before
ubiquitination. Arginylated clients retain one donor arginine each.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_arg1 import charged, free
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalProcessing(Component):
    source = (
        "One accessible terminus per client. Buffer water and protons. "
        "Assume matching 1 T steps at unit enzyme and charged tRNA. "
        "Only RARS1 charges the returning tRNA in this route."
    )
    amidase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    acidic: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    deamidate = cycle(rate=hydrolysis * amidase * client,
                      per_cycle=[move(1, client, acidic), form(1, nitrogen)])
    tag = cycle(rate=transfer * transferase * acidic * donor,
                per_cycle=[move(1, acidic, modified), move(1, donor, released)], publish_extent=True)


ntaq1 = cell.stock(cytosol, "active_ntaq1", U)
ate1 = cell.stock(cytosol, "active_ate1", U)
client = cell.stock(cytosol, "n_terminal_gln_client", U)
acidic = cell.stock(cytosol, "n_terminal_glu_client", U)
modified = cell.stock(cytosol, "arginylated_glu_client", U)
route = TerminalProcessing(amidase=ntaq1, transferase=ate1, client=client, acidic=acidic,
                           modified=modified, donor=charged, released=free, nitrogen=ammonium)
parts: tuple[Component, ...] = (route, *(
    p for e in (ntaq1, ate1) for p in (
        synthesis(e, 0.05 * U / T, source="Assume effective supply at 1 U steady state."),
        degradation(e, 0.05 / T, source="Assume slow 20 T turnover across the pulse."),
    )
))
start: dict[Stock, Quantity] = {
    ntaq1: 1 * U, ate1: 1 * U, client: 0 * U, acidic: 0 * U, modified: 0 * U,
}


# ATE1 (UniProt O95260, RHEA:10208) supplies the cytosol pool read by TerminalProcessing.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ATE1", ate1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
