"""Human airway IDA d. Supply a DNAH1 cohort in place of the same
amount of generic l12_spokes precursor. Compare limiting versus ample
TTC12 with DNAH7 cargo present. Count one heavy chain across immature,
ready, in transit, delivered and added active motor including loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_dnah7 import InnerArmDelivery
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_kif3 import motor as kinesin
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots
from runs.contributions.l12_spokes import motor
from runs.contributions.l12_ttc12 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SingleHeadAssembly(Component):
    source = (
        "R-HSA-9998788. PMID 31978331 human airway epithelial localization "
        "supports TTC12 dependence for DNAH1. Treat DNALI1, TTC29 and "
        "ZMYND12 as already supplied within one immature arm equivalent. "
        "Assume retained TTC12 and borrow the unit-input maturation "
        "hazard from l12_ttc12. Resolve transport separately with the "
        "DNAH7 carrier assumptions. Assume ample d-specific docking sites "
        "and 1 T insertion, independent of DNAH7 vacancies."
    )
    factor: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    maturation = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    prepare = flow(source=pending, target=cargo, rate=maturation * factor * pending)
    install = flow(source=arrived, target=active, rate=insertion * arrived, publish_total=True)


pending = cell.stock(cytosol, "immature_dnah1_arm", U)
cargo = cell.stock(cytosol, "preassembled_dnah1_arm", U)
loaded = cell.stock(cilium, "dnah1_arm_on_ift", U)
arrived = cell.stock(cilium, "delivered_dnah1_arm", U)
parts: tuple[Component, ...] = (
    SingleHeadAssembly(factor=factor, pending=pending, cargo=cargo, arrived=arrived, active=motor),
    InnerArmDelivery(cargo=cargo, kinesin=kinesin, slot=slots, loaded=loaded,
                     delivered=arrived, atp=atp_c, adp=adp_c, pi=phosphate_c).named("ida_d_transit"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pending, cargo, loaded, arrived)}
