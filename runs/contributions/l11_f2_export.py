"""Compare competition for PS during a hepatic secretory pulse.
One occupied PS site accompanies one prothrombin in the balance.
Stop at reversible association of the intact secreted zymogen.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_atp11a import outer_ps
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gas6 import Gas6Occupancy, GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProthrombinTransit(GlaProcessing):
    source = (
        "R-HSA-159843. Assume bulk COPII transit of carboxylated pro-F2 "
        "and FURIN removal of only the propeptide in the Golgi. Borrow "
        "GAS6 1/(U T) binding, 1 T cut and 2 T exit. Water buffered."
    )


class ProthrombinExposure(Gas6Occupancy):
    source = (
        "PMID 9136872, PMC21324. Assume a calcium-replete exposed "
        "surface and one limiting PS site per prothrombin. Borrow GAS6 "
        "0.5/(U T) encounter and 0.5/T release, applying the observed "
        "roughly 100-fold difference to protein Z in l11_proz. Both "
        "absolute rates and common 1 U midpoint are assumptions."
    )


er, loaded, outbound, pro, held, mature, peptide, outside, occupied = states = tuple(
    cell.stock(cytosol, "gla_f2_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "furin_bound", "zymogen", "propeptide",
        "outside", "on_ps",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("pro_f2_exit"),
    ProthrombinTransit(pro=pro, enzyme=furin, held=held, mature=mature, peptide=peptide),
    SurfaceDelivery(arrived=mature, exposed=outside).named("f2_secretion"),
    ProthrombinExposure(ligand=outside, lipid=outer_ps, occupied=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
