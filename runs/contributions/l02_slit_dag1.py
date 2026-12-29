"""R-HSA-9010872 and PMID 23217742. Track full-length SLIT2 bearing
the C-terminal DAG1 contact. Assume a competent matriglycan-bearing
alpha/beta pair at the neural surface, without muscle sarcoglycans.
Reversible retention in a patch spatially separate from ROBO1/2 is
a limiting case. Distinct binding domains could permit co-presentation.

At fixed SLIT2 and ROBO1 compare SRGAP1 recruitment with and without
neural routing of competent Golgi DAG1. Count retained once in SLIT2
and in each DAG1 subunit balance. Do not count generic surface cargo
as a second source of identifiable DAG1.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_robo1 import ligand
from runs.contributions.l02_slit2 import SlitRetention
from runs.contributions.l03_dystroglycan import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuralPairDelivery(Component):
    source = (
        "Select the optional neural destination with dispatch 0.5/T "
        "as for generic surface delivery. Zero default disables this "
        "destination outside the neural pulse. Stable pair on surface."
    )
    cargo: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    dispatch = parameter(0 / T, nonnegative=True)
    expose = flow(source=cargo, target=surface, rate=dispatch * cargo, publish_total=True)


class NeuralSlitRetention(SlitRetention):
    source = "Assume one accessible site and the laminin-111 encounter and release scales."


pair = cell.stock(cytosol, "neural_surface_matriglycan_dag1", U)
retained = cell.stock(cytosol, "neural_surface_dag1_slit2", U)
delivery = NeuralPairDelivery(cargo=ready, surface=pair)
parts: tuple[Component, ...] = (
    delivery, NeuralSlitRetention(fragment=ligand, ligand=pair, complexed=retained),
)
start: dict[Stock, Quantity] = {pair: 0 * U, retained: 0 * U}
