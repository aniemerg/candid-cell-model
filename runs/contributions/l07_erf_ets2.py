"""P50548. Nuclear ERF couples ERK2 export to ETS2 synthesis.

PMID 7588608, ETS2 promoter binding and repression assays. Limit
repression to the H1 regulatory unit. Assume only unmodified ERF
engages and that ERK2 phosphorylation requires release first. Use
0.001 U promoter weight for the responsive cohort. Rapid message
maturation, export and nuclear ETS2 arrival are lumped.

At equal ERF and CDK10 vary active ERK2. Follow loss of promoter
repression, cyclin M-dependent ETS2 licensing and COP1 access for
other clients. Count one ERF and one site in the inhibited state.
Every translated ETS2 enters l12_cdk10 exactly once and retains
its existing proteasomal loss route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_erf import free
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_cdk10 import ets
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ErfSite(PromoterBinding):
    source = "Assume 1/(U T) accessible promoter capture and 2 T dwell as for ZBTB14."


site = cell.stock(nucleus, "ets2_h1_vacant", U)
held = cell.stock(nucleus, "ets2_h1_erf", U)
message, inactive, busy = states = tuple(cell.stock(cytosol, "ets2_" + key, U)
                                        for key in ("message", "inactive", "ribosomes"))
parts: tuple[Component, ...] = (
    ErfSite(free=free, vacant=site, bound=held, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=free).named("erf_h1_access"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=site, message=message).named("ets2_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("ets2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=ets).named("translate_ets2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, site, held)}
