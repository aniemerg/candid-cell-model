"""O75610 LEFTY1. The CFC1 coreceptor is the partner LEFTY had not
yet been given.

UniProt O75610: secreted; required for left-right axis
determination as a regulator of LEFTY2 and NODAL. PMID 15150278
(Chen and Shen, Curr Biol 2004; transfected cells and embryo assays
with mouse proteins): Lefty binds Nodal, and separately binds the
EGF-CFC coreceptors Cripto and Cryptic, blocking the Nodal receptor
complex in both ways. PMID 10053005 is the packet's pathway
reference. Human conservation assumed.

Already in the cell: l06_nodal_lefty holds the NODAL dimer and
surface CRIPTO with the pooled secreted LEFTY, and names CFC1 as not
coupled. Step added: one secreted LEFTY holds one free surface CFC1
(Cryptic) of l06_cfc1, returned intact on release. Partner held:
CFC1. Second signaling step: held CFC1 cannot pair with ALK4, so
fewer CFC1 receptor assemblies capture NODAL and less SMAD2 is
doubly phosphorylated through that branch; LEFTY held on CFC1 is
also unavailable for NODAL and CRIPTO. At matched NODAL with CFC1
and no CRIPTO, vary LEFTY and compare CFC1:ALK4 pairs and SMAD2
marks, where before this file LEFTY acted on that branch through
NODAL alone. LEFTY is conserved over free + its three held forms
apart from supply and loss. CFC1 is conserved over free + LEFTY-held
+ two per receptor pair.

Assumed: one LEFTY per CFC1 with the capture and residence that
l06_nodal_lefty borrows for CRIPTO, so the two coreceptors are
equivalent per unit. No affinity is reported. LEFTY1 and LEFTY2
stay pooled. Induction of LEFTY1 by NODAL signaling is left out, not
set to zero: the SMAD2 mark here is shared with other ligands and
would switch LEFTY on outside its embryonic context. Embryonic or
pluripotent context, off without the optional LEFTY supply.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cfc1 import free as cfc1
from runs.contributions.l06_nodal_lefty import LeftyHold, lefty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LeftyCrypticHold(LeftyHold):
    source = (
        "PMID 15150278 for Lefty binding to Cryptic. Borrow the "
        "l06_nodal_lefty contact: 1/(U T) capture and 2 T residence, "
        "one LEFTY per free CFC1. Only CFC1 outside a receptor pair "
        "is captured."
    )


with_cfc1 = cell.stock(cytosol, "lefty_surface_cfc1", U)
# Free LEFTY keeps its policy in l06_nodal_lefty; free CFC1 gets one
# in l06_cfc1. The held form has one draw, its release.
parts: tuple[Component, ...] = (
    LeftyCrypticHold(receptor=lefty, sites=cfc1, occupied=with_cfc1).named("l05_lefty_cfc1_hold"),
)
start: dict[Stock, Quantity] = {with_cfc1: 0 * U}
