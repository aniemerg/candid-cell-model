"""Optional envelope nodes represented on their cytosolic face as in l12_linc.

Supply intact CPX-7674 nodes to redistribute kinesin and change ATP available
to the shared pump. Each mobile or occupied node holds six SUN2, six SYNE4
and three zinc ions (R03 Identifiers). No exchange with SUN1-SYNE3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NesprinMotor(Component):
    source = (
        "CPX-7674 Description and Roux et al. PMC2650131, mammalian cell "
        "nesprin-4 association with kinesin-1. Assume one accessible motor "
        "per node, rapid track availability and relief of inhibition after "
        "tethering. Association time 1 T at 1 U, residence 2 T, chosen to "
        "resolve redistribution over 4 T. One ATP to ADP per motor cycle "
        "with phosphate implicit, assumed 1 cycle/T at 1 U ATP. No inference "
        "of nuclear displacement from hydrolysis."
    )
    node: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Allocate mobile motor between retirement and capture at twice nominal demand.
    capacity = parameter(2 / T, nonnegative=True)
    access = share(motor, capacity=capacity * motor, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=association * node * motor,
                 per_cycle=[spend(1, node), spend(1, motor), form(1, occupied)])
    release = cycle(rate=escape * occupied,
                    per_cycle=[spend(1, occupied), form(1, motor), form(1, node)])
    step = flow(source=atp, target=adp, rate=turnover * occupied * atp, publish_total=True)


nodes = cell.stock(cytosol, "cpx7674_available", U)
mobile = cell.stock(cytosol, "mobile_kinesin1", U)
occupied = cell.stock(cytosol, "cpx7674_kinesin1", U)
coupling = NesprinMotor(node=nodes, motor=mobile, occupied=occupied, atp=atp_c, adp=adp_c)
supply = synthesis(mobile, 0.01 * U / T, source="Assume slow assembly balancing free motor loss at 1 U.")
loss = degradation(mobile, 0.01 / T, source="Assume 100 T free lifetime and protection while docked.")
# Several routes spend mobile kinesin-1: nesprin-4 coupling here,
# the Miro1 and Miro2 runs and the TRAK1 route in l02_rhot2_trak1.
parts: tuple[Component, ...] = (
    coupling, supply, loss, Access(pool=mobile).named("mobile_kinesin1_access"),
)
start: dict[Stock, Quantity] = {nodes: 0 * U, mobile: 1 * U, occupied: 0 * U}
