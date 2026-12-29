"""Local protein S competes with GAS6 for exposed PS.
Count one limiting PS per bound ligand alongside both membrane leaflets.
Assume the free fraction reaches the same surface without plasma dilution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_atp11a import outer_ps
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gas6 import Gas6Occupancy, GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProProteinS(GlaProcessing):
    source = (
        "R-HSA-159729. Select carboxylated pro-PROS1. Assume shared "
        "COPII export, Golgi FURIN processing and release as for GAS6 "
        "with 1/(U T) capture, 1 T cut and 2 T exit. Water buffered."
    )


class ProteinSExposure(Gas6Occupancy):
    source = (
        "PMID 12447359 serum protein S binds exposed PS on apoptotic "
        "cells. Transfer recognition only to this conditional exposed "
        "membrane. Assume free PROS1 without C4BP, buffered calcium, "
        "one accessible site per ligand and GAS6 1 U half-occupancy "
        "and 2 T dwell in absence of competitors."
    )


er, loaded, outbound, pro, held, mature, peptide, outside, occupied = states = tuple(
    cell.stock(cytosol, "gla_pros1_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "furin_bound", "mature", "propeptide",
        "outside", "on_ps",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("pros1_exit"),
    ProProteinS(pro=pro, enzyme=furin, held=held, mature=mature, peptide=peptide),
    SurfaceDelivery(arrived=mature, exposed=outside).named("pros1_secretion"),
    ProteinSExposure(ligand=outside, lipid=outer_ps, occupied=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
