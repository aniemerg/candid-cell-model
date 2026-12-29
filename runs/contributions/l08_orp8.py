"""ORP8 countertransport at ER-plasma membrane contacts.

Q9BZF1 row 666741 (IDA, PMID 26206935). Follow a PS-rich ER and
PI4P-rich surface pulse. ORP6 and ORP8 use the same lipid cohorts.
l05_orp6 owns lipid access and SAC1-mediated recovery of ER PI.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_orp6 import er_ps, pm_ps, er_pi4p as er_pip, pm_pi4p as pm_pip, sac1 as sac1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrpExchange(Component):
    source = (
        "Assume effective 1:1 exchange at established contacts proportional "
        "to both accessible substrates. Symmetric reverse term permits "
        "backflow. Pool acyl species. Borrow ORP6's unit-input 1 T scale."
    )
    carrier: Stock = reads_amount(U)
    er_ps: Stock = reads_amount(U)
    pm_ps: Stock = reads_amount(U)
    pm_pip: Stock = reads_amount(U)
    er_pip: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    forward = cycle(rate=exchange * carrier * er_ps * pm_pip,
                    per_cycle=[move(1, er_ps, pm_ps), move(1, pm_pip, er_pip)], publish_extent=True)
    reverse = cycle(rate=exchange * carrier * pm_ps * er_pip,
                    per_cycle=[move(1, pm_ps, er_ps), move(1, er_pip, pm_pip)], publish_extent=True)


orp8 = cell.stock(cytosol, "contact_orp8", U)
route = OrpExchange(carrier=orp8, er_ps=er_ps, pm_ps=pm_ps, pm_pip=pm_pip, er_pip=er_pip)
supply = synthesis(orp8, 0.02 * U / T, source="Balanced contact-site supply at 1 U.")
loss = degradation(orp8, 0.02 / T, source="Borrow 50 T lifetime from Golgi SGMS1 scenario.")
parts: tuple[Component, ...] = (route, supply, loss)
# Add PM PI4P. Count both carriers in PS redistribution and one SAC1 sink.
start: dict[Stock, Quantity] = {orp8: 1 * U}
