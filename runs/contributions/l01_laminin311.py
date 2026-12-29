"""Supply ER laminin chains and compare COPII demand at fixed other cargo.

Track one beta1 and one gamma1 in each dimer and all subsequent states.
Alpha3A joins at trimerization. Each transported unit is an entire trimer.
Keep secreted 311A distinct from laminin-111 and from integrin beta1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l05_laminin211 import beta
from runs.contributions.l05_laminin211 import gamma
from runs.contributions.l05_laminin211 import paired as dimer


class LamininAssembly(Component):
    source = (
        "CPX-1775 Identifiers, P07942, P11047 and Q16787-1 once each. "
        "Yurchenco et al. doi:10.1073/pnas.94.19.10189, laminin-1 "
        "chain assembly in mammalian cells. Borrow beta-gamma pairing "
        "before alpha capture for 311A. Assume irreversible maturation "
        "over the pulse, no separate alpha3A export. Choose 1 T per "
        "step at unit partners, comparable to shared COPII transit."
    )
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=pairing * beta * gamma,
                 per_cycle=[spend(1, beta), spend(1, gamma), form(1, dimer)])
    finish = cycle(rate=completion * alpha * dimer,
                   per_cycle=[spend(1, alpha), spend(1, dimer), form(1, trimer)], publish_extent=True)


alpha = cell.stock(cytosol, "er_lama3a", U)
trimer, loaded, outbound, golgi, secreted = (
    cell.stock(cytosol, "laminin311a_" + label, U)
    for label in ("er", "copii", "outbound", "golgi", "secreted")
)
assembly = LamininAssembly(beta=beta, gamma=gamma, alpha=alpha, dimer=dimer, trimer=trimer)
transport = coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=golgi).named("laminin311a_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("laminin311a_secretion")
parts: tuple[Component, ...] = (assembly, transport, delivery)
# No additional laminin cohort unless supplied.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha, trimer, loaded, outbound, golgi, secreted)
}
