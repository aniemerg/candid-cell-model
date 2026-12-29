"""A closed pulse of dynein-2 scaffolds competes for distal IFT-A.

CPX-26366 roster specifies P63167(6). Count six DYNLL1 equivalents
per otherwise complete partner set. Human dynein-2 structural work
(PMC6774794) motivates grouping the intermediate and light chains
into an assembly. Lump serial binding, arrival and activation into
one effective encounter. Six copies constrain yield, without imposing
sixth-order kinetics. At 6 U light chain assume 1 T assembly time.
No variant-specific speed evidence. Borrow the variant-7 return rule.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation
from cellmodel import proportional, share
from runs.contributions.l08_dynein2 import cilium, tip, RetrogradeIFT
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_cplane import available


class VariantEightAssembly(Component):
    source = "CPX-26366. Assume two tip pool turnovers per T across competing motors."
    scaffold: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    assembly = parameter((1 / 6) / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(distal, capacity=ceiling * distal, grant=proportional)
    assemble = cycle(
        rate=assembly * scaffold * light,
        per_cycle=[spend(1, scaffold), spend(6, light), form(1, active)], publish_extent=True,
    )


scaffold = cell.stock(cilium, "dynein2v8_partner_sets", U)
light = cell.stock(cilium, "dynll1", U)
active = cell.stock(cilium, "active_dynein2_variant8", U)
assembly = VariantEightAssembly(scaffold=scaffold, light=light, active=active, distal=tip)
transport = RetrogradeIFT(
    active=active, distal=tip, returned=available, atp=atp_c, adp=adp_c,
).named("dynein2v8_return")
loss = degradation(active, 0.02 / T, source="Borrow 50 T variant-7 lifetime. Retire all partners.")
parts: tuple[Component, ...] = (assembly, transport, loss)
# Supply both inputs explicitly. Assembly is the sole source of active motors.
start: dict[Stock, Quantity] = {scaffold: 0 * U, light: 0 * U, active: 0 * U}
