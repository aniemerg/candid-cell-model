"""Restrict DMPK-dependent SRF activity to a cardiac ACTC1 pulse.

PMID 12809504 supports direct T159 phosphorylation in vitro and
enhancement of cardiac actin reporters. Do not transfer this sign
to smooth muscle, where PKA studies differ (PMID 19778940).
Assume the cytosolic face of SR-associated DMPK encounters an
optional incoming SRF cohort before nuclear entry. No transport
of membrane kinase. Resolve one effective mark per preformed
dimer. This incoming pool excludes SRF fixed at other loci.

Compare fixed incoming dimers with low and high active DMPK.
Unmarked and marked dimers can arrive, but only the latter drive
this inducible increment. Count one ATP per transfer and one
additional ATP bound per newly made actin. The latter releases
Pi in the existing filament route. Track seven ACTC1 per decorated
unit. Count two SRF chains per dimer including occupied promoter.
No mark removal in the short pulse. Assume permissive cofactors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l01_actc1 as act, l01_dmpk as sr, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SrfMark(CadherinTailTransfer):
    source = "PMID 12809504. Assume 1/(U T) transfer with 1 U ATP midpoint."


class SrfArrival(Component):
    source = "Assume 1 T import and rapid folding followed by ATP loading at 1/(U T)."
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    arrive = flow(source=plain, target=basal, rate=transit * plain)
    recruit = flow(source=marked, target=active, rate=transit * marked)
    load = cycle(rate=binding * apo * atp, per_cycle=[move(1, apo, loaded), spend(1, atp)])


plain, marked, message, inactive, engaged, apo = (
    cell.stock(cytosol, label, U) for label in (
        "incoming_cardiac_srf", "incoming_srf_pt159", "actc1_mrna", "inactive_actc1_mrna",
        "actc1_ribosomes", "new_actc1_apo",
    )
)
basal, active, site, bound = (
    cell.stock(nucleus, label, U) for label in
    ("cardiac_srf_unmarked", "cardiac_srf_pt159", "actc1_promoter", "actc1_srf_pt159")
)
parts: tuple[Component, ...] = (
    SrfMark(kinase=sr.active, before=plain, after=marked, atp=atp_c, adp=adp_c),
    RemodelerAccess(pool=plain).named("incoming_srf_access"),
    SrfArrival(plain=plain, marked=marked, basal=basal, active=active, apo=apo, loaded=act.monomer, atp=atp_c),
    PromoterBinding(free=active, vacant=site, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("actc1_srf_dock"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("actc1_transcribe"),
    tr.MessageDecay(message=message, inactive=inactive).named("actc1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=apo).named("translate_actc1"),
)
# Assign 0.001 U promoter weight only in the cardiac setting.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (plain, marked, message, inactive, engaged, apo, basal, active, site, bound)
}
