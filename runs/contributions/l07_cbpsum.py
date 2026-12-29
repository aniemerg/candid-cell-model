"""SUMO1 on CBP partitions DAXX between existing nuclear clients.

R-HSA-3927959, PMID 16287980. CBP reporter and interaction studies
support SUMO-dependent DAXX recruitment and SENP2-sensitive repression.
Resolve the first SUMO only. Treat conjugated CBP as a separate
coregulator cohort pending editing. Retain basal K27 activity for
unbound conjugated CBP, withholding the DAXX-associated state from
general writing. This is a partition hypothesis, with no assignment
of intrinsic HAT inhibition or additional HDAC2 flux.

Compare matched UBC9 pulses with and without DAXX capture. Each complex
withholds one DAXX from H3.3 delivery and SPOP tagging. Both conjugated
states carry one CBP and one SUMO1. Only unmodified CBP turns over via
l07_k18. Require dissociation before donor recovery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.acetylation import Acetylation, crebbp
from runs.contributions.l07_daxx import daxx
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_senp import senp2
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class CBPTransfer(DNMT1Conjugation):
    source = "R-HSA-3927959. Assume the DNMT1 transfer scale, 1/(U T)."


class DaxxCapture(BAF45Binding):
    source = "PMID 16287980. Assume one DAXX per modified CBP with 2 T residence."


class CBPEditing(Component):
    source = "PMID 16287980. Assume editing at 0.5/T at the reference 0.5 U SENP2."
    enzyme: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    edit = cycle(rate=activity * enzyme * conjugate,
                 per_cycle=[move(1, conjugate, restored), form(1, sumo)], publish_extent=True)


tagged = cell.stock(nucleus, "sumo1_crebbp", U)
held = cell.stock(nucleus, "sumo1_crebbp_daxx", U)
start: dict[Stock, Quantity] = {tagged: 0 * U, held: 0 * U}
parts: tuple[Component, ...] = (
    CBPTransfer(loaded=charged, spent=free, reader=crebbp, modified=tagged),
    RemodelerAccess(pool=tagged).named("sumo1_crebbp_access"),
    DaxxCapture(scaffold=tagged, partner=daxx, assembled=held),
    CBPEditing(enzyme=senp2, conjugate=tagged, restored=crebbp, sumo=released),
    Acetylation(catalyst=tagged, available=unmarked, product=acetylated).named("sumo1_cbp_k27"),
)
