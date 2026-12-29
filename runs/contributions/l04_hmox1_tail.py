"""PMID 21102410 supports Star-PAP-dependent processing of human
HO-1. Re-engage TUT1 after CPSF73 cleavage and treat nuclear speckle
cofactors as permissive. Resolve a processive tail as one batch of
200 adenylate transfers, an illustrative long mammalian nuclear tail,
not a measured HMOX1 length. RHEA:11332. Assume rapid ATP and PPi
exchange. The U6 substrate kinetics are not transferred to this RNA.

Use trace input (e.g. 0.001 U HMOX1 at 1 U ATP). Vary CPSF assembly
and compare delayed TUT1 availability for U6 and TAP occupancy. One
upstream RNA per cut including held, tailed, loaded and delivered
forms. Keep message stable in this pulse. Each completed tail retains
200 AMP and releases 200 PPi. TUT1 returns to free supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_star_pap as cleavage, l04_adar2 as export
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class StarTail(Component):
    source = "Assume 1 T unit capture and 1 T ATP-limited batch at 1 U ATP, matching cleavage scale."
    polymerase: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=capture * polymerase * upstream,
                   per_cycle=[move(1, upstream, held), spend(1, polymerase)])
    extend = cycle(rate=activity * held * atp,
                   per_cycle=[move(1, held, tailed), form(1, polymerase), spend(200, atp),
                              form(200, diphosphate)], publish_extent=True)


held, tailed, loaded = (cell.stock(nucleus, name, U) for name in
                         ("hmox1_tut1_after_cut", "hmox1_tailed", "hmox1_tap"))
message = cell.stock(cytosol, "hmox1_message", U)
parts: tuple[Component, ...] = (
    StarTail(polymerase=cleavage.transferase.active, upstream=cleavage.cleaved, held=held,
             tailed=tailed, atp=atp_c, diphosphate=ppi),
    export.HostDelivery(nuclear=tailed, receptor=export.tap.pair, loaded=loaded,
                        message=message).named("hmox1_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, tailed, loaded, message)}
