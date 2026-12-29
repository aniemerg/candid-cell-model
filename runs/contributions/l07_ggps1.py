"""Sterol control of cytosolic geranylgeranyl diphosphate supply.

R-HSA-2426161 assigns NF-Y and Sp1 with SREBP1a or SREBP2.
Select the SREBP2 branch because the SREBP1 stock includes 1c.
The occupancy study (PMID 18654640, human hepatoma cells) assessed
SREBP1, so SREBP2 action here is a Reactome inference. Use a
competent hepatic template only when supplied.

Vary SREBP2 at fixed NF-Y, Sp1, 0.001 U promoter and FPP. Count
one trimer, one Sp1 and two mature chains per occupied promoter.
Follow induced hexamer supply, FPP diversion from dolichol, and
GGPP available for YKT6. Each extension releases one PPi. Product
inhibition remains in the shared extension reaction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l12_ggps1 as target, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_fasn_sre import FasnSterol, trimer, sp1
from runs.contributions.l07_sirt1_expression import SirtSupply
from runs.contributions.l07_srebp2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Ggps1Binding(FasnSterol):
    source = "Borrow FASN concerted footprint at 1 T for unit inputs and a 2 T residence."


class Ggps1Supply(SirtSupply):
    source = "Borrow 0.001 U midpoint and twofold limit. Existing supply absorbs translation and six-chain assembly."


site = cell.stock(nucleus, "ggps1_promoter", U)
occupied = cell.stock(nucleus, "ggps1_srebp2_nfy_sp1", U)
message = cell.stock(cytosol, "ggps1_mrna", U)
inactive = cell.stock(cytosol, "ggps1_inactive_mrna", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, message, inactive)}
parts: tuple[Component, ...] = (
    Ggps1Binding(factor=active, y=trimer, sp=sp1, vacant=site, occupied=occupied),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("ggps1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("ggps1_decay"),
    Ggps1Supply(supply=target.supply.produce, message=message),
)
