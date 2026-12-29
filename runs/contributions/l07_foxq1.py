"""Occupancy of the CDH1 E-box by FOXQ1 during an epithelial pulse.

R-HSA-9768079 and PMID 21285253 report E-box binding and repression
in mammary cell models. Borrow only direct occupancy for a conditional
human promoter comparison. Use the shared ZEB2 footprint and assume
full suppression while bound. No cellular phenotype is inferred.

At fixed total promoter, compare loss of basal output against loss of
KLF4 occupancy. Sites already held by ZEB factors cannot also recruit
FOXQ1. Only released sites can rejoin the l04_zeb2 RNA production
pool or bind activators. Reuse existing CDH1 export and translation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l04_zeb2 import PairedFootprint, vacant
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Foxq1Footprint(PairedFootprint):
    source = "Q9C009. Borrow ZEB2 1/(U T) accessible-site capture and 2 T mean residence."


factor = cell.stock(nucleus, "free_foxq1", U)
bound = cell.stock(nucleus, "cdh1_foxq1", U)
parts: tuple[Component, ...] = (
    Foxq1Footprint(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=factor).named("foxq1_access"),
    synthesis(factor, 0 * U / T, source="Optional competent FOXQ1 pulse."),
    degradation(factor, 0.1 / T, source="Match FOXA2 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
