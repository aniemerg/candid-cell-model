"""Partition a hepatic Mediator cohort before inducible FASN supply.

PMID 28223413 supports CK2-mediated MED17 S53 phosphorylation for
USF1-dependent FASN activation and inhibition by p38 marking T570.
Use active surface INSR as an effective upstream signal permitting
the S53 reaction. No direct receptor transfer to Mediator or global
CK2 activation. Assume rapid nuclear access to shared kinases and
ATP, one MED17 per competent complex, and resident USF1. Isolate
the first mark during a short pulse, leaving reversal unresolved.

Compare active INSR at fixed p38, 0.5 U MED17 sets and 0.001 U
template. Follow newly supplied apo dimers, AASDHPPT demand, and
palmitate available to ACSL1. Existing dimer supply represents
translation and assembly. Count one set per occupied promoter,
one ATP per marked set including promoter-bound, and two CoA
transfers per fully matured dimer. Do not alter basal supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l02_fasn as fas, l06_cdh1_ck2 as ck, transcription as tx, translation as tr
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_insr import active as insr
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sirt1_expression import SirtSupply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Med17Choice(Component):
    source = "PMID 28223413. Borrow CK2 1/(U T) scale for both marks, assume 1 U INSR and ATP midpoints."
    unmarked: Stock = reads_amount(U)
    permitting: Stock = reads_amount(U)
    excluded: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    ck2: Stock = reads_amount(U)
    p38: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    _common = rate * unmarked * atp / (1 * U + atp)
    s53 = cycle(rate=_common * ck2 * signal / (1 * U + signal),
                per_cycle=[move(1, unmarked, permitting), move(1, atp, adp)])
    t570 = cycle(rate=_common * p38, per_cycle=[move(1, unmarked, excluded), move(1, atp, adp)])


class FasnSupply(SirtSupply):
    source = "Borrow SIRT1 twofold maximum and 0.001 U mRNA midpoint for apo dimer supply."


plain, marked, blocked, site, bound = (
    cell.stock(nucleus, label, U) for label in
    ("med17_sets", "med17_ps53", "med17_pt570", "fasn_usf1", "fasn_usf1_med17_ps53")
)
message = cell.stock(cytosol, "fasn_induced_mrna", U)
inactive = cell.stock(cytosol, "inactive_fasn_mrna", U)
supply, = (p for p in fas.parts if isinstance(p, pt.Synthesis) and p.protein is fas.apo)
parts: tuple[Component, ...] = (
    Med17Choice(unmarked=plain, permitting=marked, excluded=blocked, signal=insr,
                ck2=ck.active, p38=p38, atp=ck.atp_c, adp=ck.adp_c),
    RemodelerAccess(pool=plain).named("med17_sets_access"),
    PromoterBinding(free=marked, vacant=site, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("med17_fasn_dock"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("med17_fasn_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("med17_fasn_decay"),
    FasnSupply(supply=supply.produce, message=message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, marked, blocked, site, bound, message, inactive)}
