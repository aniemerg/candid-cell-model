"""Regulate mevalonate supply through the human HMGCR promoter.

R-HSA-1655826. PMID 8647822 (HepG2 transfection, hamster reductase
promoter) found SREBP-1 bound to two adjacent sites inside the
reductase sterol element. Mutations that removed binding removed
activation. Activation was weaker than at the LDL receptor, so a
further limiting protein was inferred. The Reactome event names NF-Y
as that regulator. PMID 18413311 (mouse liver ChIP, borrowed) found
both SREBP-1 and SREBP-2 on this promoter, so either mature pool may
load it. Assume ordered occupancy by two dimers of one type after
NF-Y, and leave mixed loading unresolved. Only a doubly occupied
template is taken as productive.

Compare SREBP release at fixed NF-Y, HMG-CoA and NADPH. Induced
message raises the existing ER reductase delivery in l10_hmgcs1, so
MVK sees more mevalonate and HMGCLL1 less HMG-CoA. AMPK inactivation
and INSIG-dependent tagging still act on the same enzyme pool. Count
one trimer per primed, single or double template, and two or four
mature chains. The twofold protein ceiling is an assumption because
reporter induction does not measure enzyme renewal.

The event also sits under PPARA-dependent expression with MED1,
NCOA1 and NCOA2 as regulators. PMID 20110263 (HepG2 ChIP-chip and
expression profiling with GW7647) assigned an agonist-induced
PPARalpha-binding region to HMGCR and found its expression induced.
Add one PPARA element with free NCOA1 as the coactivator, assumed
independent of NF-Y and SREBP occupancy. Its output joins the same
induced message and shares the same ceiling. Borrow direction only.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_hmgcs1 as target, transcription as tx, translation as tr
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_lss import SterolSupply
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebp1_release import LdlrBinding, active as first
from runs.contributions.l07_srebp2 import active as second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ReductaseTemplate(MNTTemplate):
    source = (
        "PMID 8647822. Borrow MNT productive weight and rapid export per "
        "open, doubly occupied template. Basal output stays in the "
        "existing l10_hmgcs1 supply."
    )


site = cell.stock(nucleus, "hmgcr_promoter", U)
primed = cell.stock(nucleus, "hmgcr_nfy", U)
message = cell.stock(cytosol, "hmgcr_induced_mrna", U)
inactive = cell.stock(cytosol, "hmgcr_inactive_mrna", U)
# One owner for reductase supply. Induction scales it and adds no second source.
supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.hmgcr)
parts: tuple[Component, ...] = (
    PromoterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                    closed=ac.closed).named("l04_hmgcr_nfy_contact"),
    # The NF-Y contact here and the EGR2 element of l07_hmgcr_egr2 both
    # draw the vacant promoter, so its one policy sits here.
    RemodelerAccess(pool=site).named("l04_hmgcr_promoter_access"),
    RemodelerAccess(pool=primed).named("l04_hmgcr_nfy_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_hmgcr_induced_decay"),
    SterolSupply(supply=supply.produce, message=message).named("l04_hmgcr_induction"),
)
# Assume the DHCR7 template scale of 0.001 U and LDLR contact rates for both factors.
start: dict[Stock, Quantity] = {site: 0.001 * U, primed: 0 * U, message: 0 * U, inactive: 0 * U}
for label, factor in (("hmgcr_srebp1", first), ("hmgcr_srebp2", second)):
    single = cell.stock(nucleus, label + "_single", U)
    double = cell.stock(nucleus, label + "_double", U)
    start.update({single: 0 * U, double: 0 * U})
    parts += (
        LdlrBinding(factor=factor, site=primed, bound=single).named("l04_" + label + "_first"),
        RemodelerAccess(pool=single).named("l04_" + label + "_access"),
        LdlrBinding(factor=factor, site=single, bound=double).named("l04_" + label + "_second"),
        ReductaseTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                          available=double, message=message).named("l04_" + label + "_output"),
    )
# PMID 20110263. The PPARA element feeds the induced message declared above.
_ppara, _amounts, _ = ppara_message("hmgcr", ncoa1, message=message)
parts += _ppara
start.update(_amounts)
