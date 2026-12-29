"""CETP in an optional HDL-rich plasma compartment.

RHEA:43348 (P11597) specifies cholesteryl oleate. Reactome R-HSA-8964058
supports HDL association and transfer to LDL. Follow an initial pulse
of HDL ester into an LDL sink. Ignore reverse label transfer and background
neutral lipid exchange. Assume rapid mixing between HDL particles and
count ester reaching LDL cumulatively, even after LDL uptake.
Compare ester transfer at matched LDL and LDLR input with varying
extracellular apoF. Use a fixed total available apoF pulse. ApoF
re-equilibrates upon uptake without reducing receptor access.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_galnt11 import ldl
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EsterTransfer(Component):
    source = (
        "Borrow SCARB1 docking scale 1/(U T) and lifetime 1 T. Assume "
        "one HDL site per particle shared with PLTP and SCARB1. "
        "Assume 1/T turnover per complex at saturating donor label "
        "and LDL, each half-saturating at 1 U. LDL encounter is transient. "
        "Q13790 PMC3220293 and PMC8020876: LDL composition determines "
        "apoF association and LDL-associated apoF suppresses transfer. "
        "Assume permissive composition, one effective site, complete "
        "exclusion of CETP on occupied LDL and apparent Kd 1 U. "
        "Approximate rapid bound amount by A*L/(Kd+A+L), valid at "
        "low joint occupancy. Keep oxidized LDL separate."
    )
    secreted: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    apof: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on_rate * secreted * particle,
                 per_cycle=[move(1, secreted, engaged), spend(1, particle)])
    leave = cycle(rate=off_rate * engaged,
                  per_cycle=[move(1, engaged, secreted), form(1, particle)])
    kd = parameter(1 * U, within=(0.001, 1000))
    _available = acceptor * (kd + acceptor) / (kd + apof + acceptor)
    transfer = flow(
        source=donor, target=delivered,
        rate=turnover * engaged * donor / (donor + 1 * U) * _available / (_available + 1 * U),
        publish_total=True,
    )


active = cell.stock(cytosol, "outside_cetp", U)
apof = cell.stock(cytosol, "outside_ldl_accessible_apof_total", U)
bound = cell.stock(cytosol, "cetp_bound_hdl", U)
ester = cell.stock(cytosol, "hdl_cholesteryl_oleate", U)
delivery = cell.stock(cytosol, "ldl_received_cholesteryl_oleate", U)
parts: tuple[Component, ...] = (
    EsterTransfer(secreted=active, particle=hdl, engaged=bound, apof=apof,
                  acceptor=ldl, donor=ester, delivered=delivery),
    Access(pool=active).named("free_cetp_access"),
    # CETP transfer here and SR-BI selective uptake in l08_scarb1_hdl both draw HDL ester.
    Access(pool=ester).named("hdl_cholesteryl_oleate_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced plasma supply in absence of HDL."),
    degradation(active, 0.1 / T, source="Assume only free CETP clears, mean lifetime 10 T."),
)
# Offer ester alongside HDL. Their units refer to independent amounts.
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U, ester: 0 * U, delivery: 0 * U,
                                apof: 0 * U}
