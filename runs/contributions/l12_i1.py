"""Reactome 99 R-HSA-9969536. Complete I1/f arms with one full
light-chain set per heavy/intermediate complex. Supply disjoint loose
chains and sets only, with l10_dnai4.partners and generic precursor
supply off for this pulse. PMC5896928 separates cytoplasmic assembly
from intraflagellar transport in Chlamydomonas. Transfer that order
to human motile cilia, assuming a permissive cargo adaptor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_dnah7 import InnerArmDelivery, motor as kinesin, slots, atp_c, adp_c, phosphate_c
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_dnah2 import loaded

from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FinishI1(Component):
    source = (
        "Borrow l10_dnai4 completion hazard of 1/T at unit light-chain "
        "supply. Unresolved multiplicities are included in the set. "
        "Commit both heavy chains to the assembled cargo before entry."
    )
    core: Stock = reads_amount(U)
    lights: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    completion = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=completion * core * lights,
                     per_cycle=[move(1, core, assembled), spend(1, lights)], publish_extent=True)


class I1Entry(InnerArmDelivery):
    source = (
        "Assume one assembled I1 per shared KIF3 and IFT slot. Borrow "
        "DNAH7 loading and transit in 1 T each at unit partners with "
        "one effective ATP charge. Resolve docking in l12_tether. "
        "Retirement and beat demand remain in l12_spokes."
    )


lights = cell.stock(cytosol, "i1_light_chain_sets", U)
assembled = cell.stock(cytosol, "complete_i1_before_ift", U)
train = cell.stock(cilium, "i1_arm_on_ift", U)
arrived = cell.stock(cilium, "i1_arm_unloaded", U)
finish = FinishI1(core=loaded, lights=lights, assembled=assembled)
entry = I1Entry(cargo=assembled, kinesin=kinesin, slot=slots, loaded=train, delivered=arrived,
                atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (finish, entry)
# At matched DNAH2 compare DNAH7 delivery across light-chain inputs.
# Count one DNAH2 and DNAH10 in loaded, assembled, train and each
# cumulative I1 delivery. Only train also retains a motor and IFT slot.
start: dict[Stock, Quantity] = {lights: 0 * U, assembled: 0 * U, train: 0 * U, arrived: 0 * U}
