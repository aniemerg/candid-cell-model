"""R-HSA-1989750. Select a permissive PPARA-responsive human
cell and surface-destined FATP1 fraction. Assume RXR and ligand
available, one MED1-containing core per coactivated PPRE as for
ACSL1. Reuse at most 0.001 U background Pol II weight and rapid
RNA export. Assume ER delivery on translation and conventional
Golgi transit for the selected fraction. No constitutive expression
or change in instantaneous membrane permeability inferred.

At equal palmitate bath compare optional site pulses for COPII
availability, FABP1 binding and ATP-to-AMP ligation. One receptor
per occupied site, one new FATP1 across each cargo stage and
surface before retirement. Leave l10_fatp1 synthesis at zero
and use its existing loss and competing C16 and C24 reactions.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_copii as coat, l10_fatp1 as target
from runs.contributions.l04_fabp1_ppara import responsive_locus
from runs.contributions.l04_mediator_pic import med
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


er, loaded, outbound, golgi = cargo = tuple(cell.stock(cytosol, "fatp1_" + k, U)
                                            for k in ("er", "loaded", "outbound", "golgi"))
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, site, message = responsive_locus("fatp1", med.core, er)
# Borrow COPII transit coefficients without inferring cargo-specific affinity.
parts += (
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi).named("fatp1_bud"),
    coat.SurfaceDelivery(arrived=golgi, exposed=target.surface).named("fatp1_delivery"),
)
start.update({s: 0 * U for s in cargo})
