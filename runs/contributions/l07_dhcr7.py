"""Recruit two SREBP2 dimers to human DHCR7 promoter.

R-HSA-2426155. PMID 25048193 identifies two SREBP2 contacts
and one NF-Y site in human promoter assays. Select SREBP2, leaving
the 1a alternative unresolved. Assume NF-Y first and require both
SREs for the inducible fraction. The intermediate lumps either
first contact. Rates are effective, without a site symmetry factor.

At matched ER 7-DHC and NADPH vary available nuclear SREBP2.
Count one trimer in each occupied promoter, two mature chains in
single and four in double. Additional message increases the same
ER DHCR7 supply serving cholesterol and desmosterol production.
Catalyst turnover and one NADPH per reduction remain downstream.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l02_sc5d as target, transcription as tx, translation as tr
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sirt1_expression import SirtSupply
from runs.contributions.l07_srebp1_release import LdlrBinding
from runs.contributions.l07_srebp2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Dhcr7Supply(SirtSupply):
    source = "Borrow 0.001 U message midpoint and twofold limit. Existing delivery includes translation and ER insertion."


site, primed, single, double = states = tuple(cell.stock(nucleus, "dhcr7_" + key, U) for key in (
    "promoter", "nfy", "nfy_srebp2_pair", "nfy_two_srebp2_pairs",
))
message = cell.stock(cytosol, "dhcr7_mrna", U)
inactive = cell.stock(cytosol, "dhcr7_inactive_mrna", U)
supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.dhcr7)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, message, inactive)}
start[site] = 0.001 * U  # Assumed sterol-responsive allocation, like SREBF2.
parts: tuple[Component, ...] = (
    PromoterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                    closed=ac.closed).named("dhcr7_nfy_binding"),
    RemodelerAccess(pool=primed).named("dhcr7_primed_access"),
    RemodelerAccess(pool=single).named("dhcr7_single_access"),
    LdlrBinding(factor=active, site=primed, bound=single).named("dhcr7_first_sre"),
    LdlrBinding(factor=active, site=single, bound=double).named("dhcr7_second_sre"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=double, message=message).named("dhcr7_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("dhcr7_decay"),
    Dhcr7Supply(supply=supply.produce, message=message),
)
