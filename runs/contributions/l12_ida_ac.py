"""Reactome R-HSA-9969542. Human respiratory organoid structures
doi:10.1038/s41586-023-06140-2 assign DNAH12 to IDAa and DNAH3 to
IDAc. Exclude DNAH11, already in proximal outer arms. Use one complete
DNALI1-containing accessory set per single head with remaining partners
and multiplicity pooled. Assume the TTC12-sensitive class in PMID
31978331 includes these arms. Do not also supply their equivalents
through generic spoke precursors or the preloaded DNAH1 branch.

At limiting accessory supply vary the a:c ratio and compare DNAH7
transport on the same IFT slots. Count each heavy chain and accessory
set once through cargo, transit and arrival, then track cumulative
installation into pooled motors. No return from retired motors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dnah7 import InnerArmDelivery
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_kif3 import motor as kinesin
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots
from runs.contributions.l12_spokes import motor
from runs.contributions.l12_ttc12 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SingleArm(Component):
    source = __doc__
    heavy: Stock = reads_amount(U)
    set_d: Stock = reads_amount(U)
    ttc12: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    # Match l01_dnah1 at one U accessory and ample docking slots.
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    prepare = cycle(rate=assembly * heavy * set_d * ttc12,
                    per_cycle=[move(1, heavy, cargo), spend(1, set_d)], publish_extent=True)
    install = flow(source=arrived, target=ready, rate=insertion * arrived, publish_total=True)


class SetAccess(Component):
    source = "Allow two single-head completions per accessory unit per T."
    pool: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)


accessory = cell.stock(cytosol, "ida_ac_dnali1_set", U)
parts: tuple[Component, ...] = (SetAccess(pool=accessory),)
start: dict[Stock, Quantity] = {accessory: 0 * U}
for gene in ("dnah12", "dnah3"):
    heavy = cell.stock(cytosol, "available_" + gene, U)
    cargo = cell.stock(cytosol, "preassembled_" + gene + "_arm", U)
    loaded = cell.stock(cilium, gene + "_arm_on_ift", U)
    arrived = cell.stock(cilium, "delivered_" + gene + "_arm", U)
    parts += (
        SingleArm(heavy=heavy, set_d=accessory, ttc12=factor, cargo=cargo,
                  arrived=arrived, ready=motor).named(gene + "_assembly"),
        InnerArmDelivery(cargo=cargo, kinesin=kinesin, slot=slots, loaded=loaded,
                         delivered=arrived, atp=atp_c, adp=adp_c, pi=phosphate_c).named(gene + "_transit"),
    )
    start.update({s: 0 * U for s in (heavy, cargo, loaded, arrived)})
