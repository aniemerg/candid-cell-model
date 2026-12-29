"""After hepatic secretion compare free PS during supply and washout.
Each occupied site accounts for one limiting PS and one protein Z.
Omit plasma dilution and soluble binding partners for this local pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_atp11a import outer_ps
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gas6 import GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProProteinZ(GlaProcessing):
    source = (
        "R-HSA-163825. Assume ER carboxylated pro-PROZ enters bulk "
        "COPII with Golgi FURIN capture at 1/(U T), 1 T processing "
        "and 2 T secretion as for GAS6. Water buffered."
    )


class ProteinZOccupancy(Component):
    source = (
        "PMC21324 discussion citing McDonald et al., human protein Z "
        "slow binding and release versus prothrombin on 75:25 PC:PS "
        "vesicles. Assume adequate calcium and PC. Choose a 10 T dwell "
        "to resolve persistence beyond the 2 T export step, retaining "
        "the GAS6 illustrative midpoint of 1 U. One limiting PS per "
        "site represents occupancy, not the total lipid footprint."
    )
    ligand: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=association * ligand * lipid, per_cycle=[move(1, ligand, occupied), spend(1, lipid)])
    leave = cycle(rate=release * occupied, per_cycle=[move(1, occupied, ligand), form(1, lipid)], publish_extent=True)


er, loaded, outbound, pro, held, mature, peptide, outside, occupied = states = tuple(
    cell.stock(cytosol, "gla_proz_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "furin_bound", "mature", "propeptide",
        "outside", "on_ps",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("proz_exit"),
    ProProteinZ(pro=pro, enzyme=furin, held=held, mature=mature, peptide=peptide),
    SurfaceDelivery(arrived=mature, exposed=outside).named("proz_secretion"),
    ProteinZOccupancy(ligand=outside, lipid=outer_ps, occupied=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
