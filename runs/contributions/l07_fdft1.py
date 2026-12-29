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


site = cell.stock(nucleus, "fdft1_promoter", U)
primed = cell.stock(nucleus, "fdft1_nfy", U)
message = cell.stock(cytosol, "fdft1_induced_mrna", U)
inactive = cell.stock(cytosol, "fdft1_inactive_mrna", U)
supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.fdft1)
parts: tuple[Component, ...] = (
    PromoterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                    closed=ac.closed).named("fdft1_nfy_contact"),
    RemodelerAccess(pool=primed).named("fdft1_nfy_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("fdft1_induced_decay"),
    SterolSupply(supply=supply.produce, message=message).named("fdft1_induction"),
)
# Match DHCR7 template scale and LDLR contact rates for both factors.
start: dict[Stock, Quantity] = {site: 0.001 * U, primed: 0 * U, message: 0 * U, inactive: 0 * U}
for label, factor in (("fdft1_srebp1", first), ("fdft1_srebp2", second)):
    single = cell.stock(nucleus, label + "_single", U)
    double = cell.stock(nucleus, label + "_double", U)
    start.update({single: 0 * U, double: 0 * U})
    parts += (
        LdlrBinding(factor=factor, site=primed, bound=single).named(label + "_first"),
        RemodelerAccess(pool=single).named(label + "_access"),
        LdlrBinding(factor=factor, site=single, bound=double).named(label + "_second"),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=double, message=message).named(label + "_output"),
    )
