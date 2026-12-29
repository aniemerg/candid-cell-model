"""Q9H4Z2. ZNF335 availability connects REST synthesis to CoREST.

PMID 23178126, neural progenitor promoter occupancy and expression,
supports ZNF335-dependent REST. Assume trithorax partners permissive
and allocation exclusive with CNOT6 binding. No independent methyl
transfer. PMID 10449787 supports REST-CoREST association. Assume a
single shared RCOR1-HDAC2-KDM1A set binds one newly translated REST
after rapid nuclear entry. Use the same K4 chemistry as SAMD1-bound
CoREST, with local K27 substrates outside this pulse.

At matched ZNF335 vary CNOT6 and follow REST message and CoREST
remaining for HES1 repression. Count one ZNF335 on the occupied REST
site and one REST in each mixed complex. All KDM1A turnover and supply
remain with the existing CoREST route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_lsd1 as lsd, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_znf335 import free
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_samd1 import SamdContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class RestSite(PromoterBinding):
    source = "Use HOXA1 association at 1/(U T) and 2 T residence on accessible promoter."


site, bound, chain, held = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "rest_promoter", "rest_znf335", "free_rest_nrsf", "rest_nrsf_corest",
))
message, busy, inactive = cyt = tuple(cell.stock(cytosol, "rest_nrsf_" + key, U)
                                      for key in ("message", "ribosomes", "inactive"))
parts: tuple[Component, ...] = (
    RestSite(free=free, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("rest_nrsf_transcription"),
    tr.MessageDecay(message=message, inactive=inactive).named("rest_nrsf_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_rest_nrsf"),
    degradation(chain, 0.1 / T, source="Borrow CoREST free 10 T lifetime."),
    SamdContact(reader=lsd.corest, free=chain, bound=held).named("rest_nrsf_capture"),
    lsd.K4Oxidation(active=held, zero=lsd.me0, mono=lsd.me1, di=lsd.me2,
                    carbon=lsd.released, oxidant=lsd.peroxide).named("rest_nrsf_k4"),
    RemodelerAccess(pool=free).named("znf335_access"),
    RemodelerAccess(pool=chain).named("rest_nrsf_access"),
)
# Reserve 0.001 U only in a neural progenitor scenario.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
