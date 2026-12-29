"""NF-Y and SREBP2 couple SC5D renewal to the DHCR7 substrate pool.

R-HSA-1655852 and R-HSA-2426164 specify the joint promoter.
Select SREBP2, with SREBP1a unresolved in the shared 1a/c stock.
Borrow the NF-Y-first assumption from DHCR7 but use a single
effective dimer footprint. Count one NF-Y trimer in either primed
or occupied and two SREBP2 chains in occupied.

At matched lathosterol vary nuclear NF-Y with available SREBP2.
Follow induced SC5D message, active desaturase and 7-DHC delivery
to DHCR7. Two reduced b5 units are oxidized per desaturation,
so enzyme induction alone cannot sustain production.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l02_sc5d as target, transcription as tx, translation as tr
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_lss import SterolSupply
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebp1_release import LdlrBinding
from runs.contributions.l07_srebp2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


def nfy_response(gene, processes, enzyme):
    """Use DHCR7 template scale and LDLR dimer capture, with effective protein delivery."""
    supply, = (p for p in processes if isinstance(p, pt.Synthesis) and p.protein is enzyme)
    site = cell.stock(nucleus, gene + "_sre", U)
    primed = cell.stock(nucleus, gene + "_nfy", U)
    bound = cell.stock(nucleus, gene + "_nfy_srebp2", U)
    message = cell.stock(cytosol, gene + "_induced_mrna", U)
    inactive = cell.stock(cytosol, gene + "_inactive_mrna", U)
    return (
        PromoterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                        closed=ac.closed).named(gene + "_nfy_contact"),
        RemodelerAccess(pool=primed).named(gene + "_primed_access"),
        LdlrBinding(factor=active, site=primed, bound=bound).named(gene + "_sre_contact"),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=bound, message=message).named(gene + "_sre_output"),
        tr.MessageDecay(message=message, inactive=inactive).named(gene + "_induced_decay"),
        SterolSupply(supply=supply.produce, message=message).named(gene + "_induction"),
    ), {site: 0.001 * U, primed: 0 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U}


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = nfy_response("sc5d", target.parts, target.sc5d)
