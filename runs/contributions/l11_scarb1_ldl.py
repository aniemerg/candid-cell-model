"""At fixed surface SCARB1, vary the dilute oxidized LDL pulse.
Compare HDL docking and lysosomal delivery. Count HDL-bound sites
alongside LDL-bound, internal, vacant and free receptor. Include
surface and internal LDL in the shared ester tracer balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_colec12 import CollectinUptake
from runs.contributions.l11_msr1 import particle, ester
from runs.contributions.l11_scarb1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WholeParticleUptake(CollectinUptake):
    source = (
        "R-HSA-2512800. Gillotte-Taylor et al., J Lipid Res 2001 "
        "PII S0022-2275(20)30281-9, SR-BI expressing cells showed "
        "similar uptake of ester and apoB tracers in oxidized LDL "
        "particle equivalents. Select this whole-particle branch and "
        "substitute the common oleate tracer for linoleate. Assume "
        "HDL and LDL compete for one functional unit, stable receptor "
        "and COLEC12 encounter, escape, transit, recovery and access "
        "scales. No extrapolation from hepatocyte total APOB."
    )


bound = cell.stock(cytosol, "surface_scarb1_oxldl", U)
internal = cell.stock(cytosol, "endosomal_scarb1_oxldl", U)
vacant = cell.stock(cytosol, "endosomal_scarb1", U)
route = WholeParticleUptake(outside=particle, site=free, bound=bound,
                            internal=internal, vacant=vacant, delivered=ester)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bound: 0 * U, internal: 0 * U, vacant: 0 * U}
