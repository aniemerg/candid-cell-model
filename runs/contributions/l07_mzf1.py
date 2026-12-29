"""MZF1-dependent N-cadherin delivery in a permissive osteoblast.

P28698, PMID 15541732. Human promoter binding, reporter and RNA
data support a positive contribution of MZF1. Select one responsive
element with an available Sp1 background, omitting changes in Sp3
and any basal transcription independent of this site. Do not infer
a required MZF1-Sp1 heteromer. Use rapid RNA export and ER targeting.
Treat Sec61 passage as one effective step including insertion, and
prodomain removal as implicit in existing Golgi to surface traffic.

With 0.001 U responsive promoter and positive PX-RICS compare zero
and available MZF1. Follow Sec61 demand, CTNNB1 partitioning between
cadherins and surface CDH2 pairs. Count occupied with free promoter,
one chain in each channel and transit state, one liberated signal
per ER delivery and one returned channel. No input to external CDH2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_preprogip as sec, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l11_pxrics import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MzfResponse(MNTTemplate):
    source = "PMID 15541732. Borrow MNT completion allocation per MZF1-bound promoter."


factor, site, bound = (cell.stock(nucleus, k, U) for k in ("available_mzf1", "cdh2_site", "cdh2_mzf1"))
message, inactive, busy, cargo, occupied, signal = states = tuple(cell.stock(cytosol, "cdh2_" + k, U)
    for k in ("mrna", "inactive", "ribosomes", "targeted", "sec61", "signal"))
start: dict[Stock, Quantity] = {x: 0 * U for x in (factor, site, bound, *states)}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional nuclear MZF1 pulse."),
    pt.degradation(factor, 0.1 / T, source="Match Sp1 free 10 T lifetime."),
    RemodelerAccess(pool=factor).named("mzf1_access"),
    PromoterBinding(free=factor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("cdh2_mzf1_binding"),
    MzfResponse(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("cdh2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cargo).named("translate_cdh2"),
    sec.GipSignalRemoval(cargo=cargo, channel=sec.site, occupied=occupied, enzyme=sec.active,
                         processed=er, signal=signal).named("cdh2_insertion"),
)
