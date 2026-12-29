"""doi:10.1038/sj.onc.1208901, human ferritin H reporter and
binding assays. Both AP1 motifs contribute. PMID 16537925 supports
JunD occupancy during erythroid differentiation. Model an optional
permissive human locus with one JunD-containing AP1 dimer and the
other motif already competent. Partner identity unresolved. No
transfer of treatment conditions or induction magnitudes.

Reserve 0.001 U or less of background weight. Assume rapid export
and track only the nuclear import-competent product cohort, separate
from effective mixed shell production. Model one inhibitory 5' IRE
with the free TFRC-binding IRPs. Vary JunD dimer at fixed ALADIN
and IRPs for FTH1 entry and TFRC protection. Count one site per
bound dimer, one message and one IRP in either repressed form.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_tfrc_ire as iron, l01_ndc1_aladin as pore
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_mnt import MNTTemplate
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol


dimer, site, bound = (
    cell.stock(nucleus, name, U) for name in ("competent_jund_ap1", "fth1_are", "fth1_jund")
)
message, first, second, busy, inactive = cyt = tuple(
    cell.stock(cytosol, "fth1_" + key, U) for key in
    ("import_cohort_mrna", "irp1", "irp2", "ribosomes", "inactive_message")
)
parts: tuple[Component, ...] = (
    # Borrow accessible 1 T unit binding and 2 T promoter residence.
    PromoterBinding(free=dimer, vacant=site, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("jund_fth1_binding"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("fth1_transcription"),
    iron.Access(pool=message).named("fth1_message_access"),
    # Match TFRC 0.5 T unit capture and 2 T dwell. Only free RNA initiates.
    iron.CapPartner(cap=message, partner=iron.apo, occupied=first).named("fth1_aco1"),
    iron.CapPartner(cap=message, partner=iron.irp2.free, occupied=second).named("fth1_irp2"),
    tr.MessageDecay(message=message, inactive=inactive).named("fth1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=pore.cargo).named("fth1_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dimer, site, bound, *cyt)}
