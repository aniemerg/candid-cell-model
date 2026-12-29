"""Nuclear CDK7-cyclin H-MAT1 partitions between TFIIH and CDK priming.

OPM-P51946-Q13285, PMID 17901130 supports TFIIH-associated CDK7
phosphorylation of SF-1 S203. Cyclin H belongs to CAK. Use the shared
trimer, not total hepatocyte CCNH (PMID 35579278). Select a conditional
gonadal INHA reporter and restrict transfer to bound untagged SF-1
(PMC2630698 suggests reduced access after SUMOylation).

At equal SF-1 and CAK, supply TFIIH core and compare CDK4 activation
with INHA reporter gain. One CAK per holoenzyme. One ATP per S203.
Both marked receptor forms retain phosphate. Assume rebinding only
at INHA during a short encounter window. Leave existing SUMO-sensitive
output on the other sites intact. No change to general Pol II activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l10_nr5a1 as sf, transcription as tx
from runs.contributions.l02_cdk4_release import cak, atp_c, adp_c
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CoreCapture(BAF45Binding):
    source = "Assume TFIIH core capture at 1/(U T), 2 T dwell and protection of bound CAK."


class S203Transfer(MitfKinase):
    source = "PMID 17901130. Borrow CAK CDK4 rate 1/(U² T)."


class PhosphoReporter(Component):
    source = (
        "Assume 1.5-fold gain in completion weight relative to unmarked "
        "SF-1. Keep the INHA pulse within residual transcript allocation."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    gain = parameter(1.5, nonnegative=True)
    transcribe = flow(source=external("implicit_nucleotides"), target=rna,
                      rate=gain * ac.elongation.turnover * productive * bound / (actb + aldh2 + 1 * U),
                      publish_total=True)


core, holo, marked, bound = (cell.stock(nucleus, key, U) for key in (
    "cak_recruitable_tfiih_core", "tfiih_cdk7_ccnh_mat1", "s203p_nr5a1", "inha_s203p_nr5a1",
))
parts: tuple[Component, ...] = (
    CoreCapture(scaffold=core, partner=cak, assembled=holo).named("sf1_cak_corecapture"),
    S203Transfer(enzyme=holo, before=sf.bound, after=bound, atp=atp_c, adp=adp_c),
    sf.InhaBinding(free=marked, vacant=sf.vacant, bound=bound,
                   opened=ac.opened, closed=ac.closed).named("inha_s203p_binding"),
    PhosphoReporter(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     bound=bound, rna=sf.rna),
    RemodelerAccess(pool=sf.bound).named("inha_sf1_access"),
    RemodelerAccess(pool=cak).named("free_cak_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, holo, marked, bound)}
