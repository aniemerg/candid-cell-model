"""Erythroid ALAS2 expression joins GATA1 allocation to IRP1 and CLPX.

P15976 PMID 23935018 supports intronic GATA1-dependent enhancement
of human ALAS2. PMC5314798 motivates an effective enhancer contact
with TAL1. Select E47 as partner, assume other scaffolds permissive
and collapse enhancer communication to one template. PMC3953295
supports IRP1 repression of Alas2 initiation in mouse erythroid
models. Transfer direction to the human cohort. Bound 5' IRE masks
initiation while allowing ribosome runoff. No change to Fe-S state.

With GATA1 and TAL1 available, compare IRP1 at 0.001 U sites.
Follow TFRC protection, CLPX occupancy and ALAD substrate supply.
One productive template holds one GATA1 and one TAL1-E47 pair.
Each translated chain delivers one apo site. Existing CLPX and
spontaneous loading require PLP before shared matrix activity.
Keep separate direct holoenzyme delivery off for this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_clpx import apo
from runs.contributions.l04_tfrc_ire import apo as irp1, CapPartner
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_ikaros import gata1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tal1 import EpbSite, EpbOutput, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GataCoactivation(BAF45Binding):
    source = "Assume GATA1 first and 1/(U T) recruitment with 2 T residence as at EPB42."


class AlasImport(Component):
    source = "Borrow ACADM 1 T delivery, assuming permissive mitochondrial import and processing."
    precursor: Stock = reads_amount(U)
    matrix_site: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = flow(source=precursor, target=matrix_site, rate=transit * precursor)


site, primed, bound = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "alas2_enhancer", "alas2_gata1", "alas2_gata1_tal1_e47",
))
message, inactive, masked, busy, chain = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "alas2_message", "alas2_inactive", "alas2_irp1", "alas2_ribosomes", "alas2_precursor",
))
parts: tuple[Component, ...] = (
    EpbSite(free=gata1, vacant=site, bound=primed, opened=ac.opened, closed=ac.closed).named("alas2_contact"),
    GataCoactivation(scaffold=primed, partner=pair, assembled=bound),
    EpbOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message).named("alas2_output"),
    CapPartner(cap=message, partner=irp1, occupied=masked).named("alas2_ire_binding"),
    tr.MessageDecay(message=message, inactive=inactive).named("alas2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_alas2"),
    AlasImport(precursor=chain, matrix_site=apo),
    *(RemodelerAccess(pool=s).named(f"alas2_access_{i}") for i, s in enumerate((gata1, primed, message, apo))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
