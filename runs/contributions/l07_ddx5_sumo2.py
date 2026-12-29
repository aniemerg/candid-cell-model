"""Competing K53 tags on the same nuclear DDX5 cofactor.

R-HSA-3900194 and PMID 17369852 support PIAS1-mediated SUMO2
and enhanced HDAC1 association. Use the direction in a permissive
nuclear context. No p53 outcome assumed. SUMO1 and SUMO2 require
the same free p68, which also undergoes basal HDAC1 binding and loss.

At equal p68 and PIAS1 compare free versus SUMO2-charged UBC9.
HDAC1 retention can compete with DDX17. Count one p68 and one
SUMO2 in both added states, one HDAC1 only in bound. Transfer
releases UBC9 and editing returns mature SUMO2 after dissociation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_ddx5 as d, l10_sumo2 as two
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_pias1 import ReceptorLicensing, pias1
from runs.nuclear_inventory import cell, nucleus


class Ddx5Transfer(ReceptorLicensing):
    source = "R-HSA-3900194. Borrow PIAS1 transfer at 1/(U² T) from ESR1 for SUMO2."


class Ddx5Capture(d.P72Marked):
    source = "PMID 17369852. Assume doubled association as for the SUMO1 state and 2 T dwell."


class Ddx5Edit(d.Sin3aReset):
    source = "Borrow SENP6 editing at 1/(U T) from RXRalpha. Specific protease unresolved."


tagged = cell.stock(nucleus, "p68_ddx5_sumo2_k53", U)
bound = cell.stock(nucleus, "p68_ddx5_sumo2_k53_hdac1", U)
parts: tuple[Component, ...] = (
    Ddx5Transfer(ligase=pias1, precursor=d.p68, productive=tagged, loaded=two.charged, spent=d.free),
    RemodelerAccess(pool=tagged).named("ddx5_sumo2_access"),
    Ddx5Capture(receptor=d.hdac, partner=tagged, held=bound),
    Ddx5Edit(protease=two.senp6, tagged=tagged, plain=d.p68, sumo=two.mature),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, bound: 0 * U}
