"""O75880. PMID 19336478 reports a mixed SCO1 thiol population and
SCO2-dependent changes in redox state in human cells. Test effective
SCO2-assisted reoxidation of the apo dithiol after CuA loading, with
no assertion of direct electron transfer to SCO2. The disulfide can
accept copper and electrons from COX17 (doi:10.1073/pnas.0800019105).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_cox17 import sco
from runs.contributions.l02_sco2 import apo, active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ScoOneReturn(Component):
    source = (
        "Assume one finite two-electron sink per disulfide, including "
        "regeneration of the SCO2 system. Use the l02_sco2 dilute "
        "1/(U² T) encounter. Buffer protons and leave terminal acceptor "
        "identity open. No copper enters or leaves during this reset."
    )
    catalyst: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = cycle(rate=activity * catalyst * thiol * oxidant,
                  per_cycle=[move(1, thiol, disulfide), move(1, oxidant, spent)],
                  publish_extent=True)


oxidant = cell.stock(matrix, "ims_sco1_pair_acceptors", U)
spent = cell.stock(matrix, "ims_sco1_reduced_acceptors", U)
parts: tuple[Component, ...] = (
    ScoOneReturn(catalyst=active, thiol=apo, disulfide=sco, oxidant=oxidant, spent=spent),
)
# Compare repeated COX20 release at fixed SCO1 and excess loaded
# COX17. SCO1 = apo + sco + holo. Each reset consumes one acceptor.
start: dict[Stock, Quantity] = {oxidant: 0 * U, spent: 0 * U}
