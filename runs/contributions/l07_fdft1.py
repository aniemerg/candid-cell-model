"""Regulate FPP commitment to squalene through the human FDFT1 promoter.

R-HSA-2426146. PMID 9604010 identifies two sterol elements
flanking one NF-Y site. Assume ordered occupancy with two dimers
of the same SREBP type, and leave mixed loading unresolved. Pool
1a and 1c as both are permitted. Count one trimer per primed,
single or double template, and two or four mature chains.

Compare SREBP2 at fixed NF-Y and FPP. Follow squalene supply to
SQLE and IPP-dependent diversion to GGPS1. Each squalene still
consumes two FPP and one NADPH. Induced mRNA alters existing ER
delivery. Keep the twofold protein ceiling as an assumption since
reporter induction does not measure protein renewal.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l11_fdft1 as target, transcription as tx, translation as tr
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_lss import SterolSupply
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebp1_release import LdlrBinding, active as first
from runs.contributions.l07_srebp2 import active as second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


def paired_sre_response(gene, processes, enzyme):
    """One NF-Y site, then a first and second dimer of one SREBP type, on an existing supply."""
    supply, = (p for p in processes if isinstance(p, pt.Synthesis) and p.protein is enzyme)
    site = cell.stock(nucleus, gene + "_promoter", U)
    primed = cell.stock(nucleus, gene + "_nfy", U)
    message = cell.stock(cytosol, gene + "_induced_mrna", U)
    inactive = cell.stock(cytosol, gene + "_inactive_mrna", U)
    made: tuple[Component, ...] = (
        PromoterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                        closed=ac.closed).named(gene + "_nfy_contact"),
        RemodelerAccess(pool=primed).named(gene + "_nfy_access"),
        tr.MessageDecay(message=message, inactive=inactive).named(gene + "_induced_decay"),
        SterolSupply(supply=supply.produce, message=message).named(gene + "_induction"),
    )
    # Match DHCR7 template scale and LDLR contact rates for both factors.
    amounts: dict[Stock, Quantity] = {site: 0.001 * U, primed: 0 * U, message: 0 * U, inactive: 0 * U}
    for label, factor in ((gene + "_srebp1", first), (gene + "_srebp2", second)):
        single = cell.stock(nucleus, label + "_single", U)
        double = cell.stock(nucleus, label + "_double", U)
        amounts.update({single: 0 * U, double: 0 * U})
        made += (
            LdlrBinding(factor=factor, site=primed, bound=single).named(label + "_first"),
            RemodelerAccess(pool=single).named(label + "_access"),
            LdlrBinding(factor=factor, site=single, bound=double).named(label + "_second"),
            MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=double, message=message).named(label + "_output"),
        )
    return made, amounts


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = paired_sre_response("fdft1", target.parts, target.fdft1)
