"""Q9Y3T9. PMID 20123734 links TAp63-NIR association to repression
of TAp63-dependent CDKN1A expression. Select nucleoplasmic NOC2L
and TAp63gamma binding units, distinct from the DeltaNp63 KRT14
input. Model only the p300-dependent increment, assuming mutually
exclusive functional occupancy after TAp63 binds. This does not
establish direct displacement or consume acetyl-CoA.

At a conditional 0.001 U promoter weight compare NIR pulses with
matched p300. Follow the available p300 and new nuclear p21 entering
PSME3 or MKRN1. Reserve one site and one TAp63 unit in each bound
state, one NIR or p300 in each ternary complex. Count one p21 per
completed chain. Keep myogenic CELF1 template separate. Assume
rapid message export and protein import. Conserve factors during
the short pulse. Total hepatocyte NOC2L half-lives of 62–68 h
(PMID 29449567) cannot calibrate this fraction in T.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_psme3 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class P21Site(PromoterBinding):
    source = "Borrow KRT14 open-dependent 1/(U T) binding and 2 T residence."


class P21Cofactor(NucleosomeContact):
    source = "Equal 1/(U T) association and 2 T residence to isolate cofactor abundance."


class P21Output(MNTTemplate):
    source = "Assume one mature CDKN1A RNA per allocated completion at the p300-bound site."


factor, nir, vacant, bound, induced, blocked = (
    cell.stock(nucleus, key, U) for key in ("tap63_gamma_units", "nucleoplasmic_noc2l",
        "cdkn1a_available", "cdkn1a_tap63", "cdkn1a_tap63_p300", "cdkn1a_tap63_nir")
)
message, inactive, engaged = (
    cell.stock(cytosol, "tap63_cdkn1a_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
parts: tuple[Component, ...] = (
    P21Site(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=bound).named("tap63_site_access"),
    P21Cofactor(reader=nir, free=bound, bound=blocked).named("nir_tap63_contact"),
    P21Cofactor(reader=p300, free=bound, bound=induced).named("p300_tap63_contact"),
    P21Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=induced, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("tap63_cdkn1a_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=client).named("translate_tap63_p21"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (factor, nir, vacant, bound, induced, blocked, message, inactive, engaged)
}
