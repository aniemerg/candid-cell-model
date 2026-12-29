"""Reactome 99 R-HSA-9969536. Complete I1/f arms with one full
light-chain set per heavy/intermediate complex. Supply disjoint loose
chains and sets only, with l10_dnai4.partners and generic precursor
supply off for this pulse. Each completion removes one equivalent of
each resolved chain into the pooled motor. l12_spokes owns motor loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l12_dnah2 import loaded
from runs.contributions.l12_spokes import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FinishI1(Component):
    source = (
        "Borrow l10_dnai4 immediate delivery and effective completion "
        "hazard of 1/T at unit light-chain supply. Unresolved light-chain "
        "multiplicities are included in the set. No return after docking."
    )
    core: Stock = reads_amount(U)
    lights: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    completion = parameter(1 / (U * T), nonnegative=True)
    install = cycle(rate=completion * core * lights,
                    per_cycle=[move(1, core, active), spend(1, lights)], publish_extent=True)


lights = cell.stock(cytosol, "i1_light_chain_sets", U)
finish = FinishI1(core=loaded, lights=lights, active=motor)
parts: tuple[Component, ...] = (finish,)
start: dict[Stock, Quantity] = {lights: 0 * U}
