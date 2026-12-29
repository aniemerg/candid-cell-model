"""TOM1L2 selects a ubiquitinated SSTR3 cohort for ciliary exit.

Q6ZVM7. PMC10133032 supports recognition of ubiquitinated ciliary
receptors and BBSome coupling. Replace part of a ciliary SSTR3 pulse
with pretagged receptor, carrying one intact K63-linked chain of
unresolved length. Keep this cohort separate through arrival. Follow
exit before deubiquitylation or surface recycling.

At matched primed coat supply vary TOM1L2 and compare ordinary SSTR3
exit and GPR161 capture. Count one receptor and tag in every tracer
state. Both capture states hold one adaptor. Loaded also retains
a BBSome and ARL6-GTP until basal delivery and phosphate release.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions import l01_arl6 as coat
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TaggedSelection(TransContact):
    source = "Assume 1/(U T) local association and 2 T residence before coat capture."


class TaggedExit(Component):
    source = (
        "Borrow SSTR3 coat loading and 2 T transit. Assume TOM1L2 "
        "recycles locally after delivery, with IFT energy implicit."
    )
    selected: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    load = cycle(rate=coat.route.loading * selected * primed,
                 per_cycle=[move(1, selected, loaded), spend(1, primed)])
    deliver = cycle(rate=coat.route.passage * loaded,
                    per_cycle=[move(1, loaded, delivered), form(1, adaptor), form(1, basal),
                               form(1, inactive), form(1, pi)], publish_extent=True)


tagged, adaptor, selected, loaded = (cell.stock(coat.cilium, name, U) for name in (
    "sstr3_k63", "available_tom1l2", "tom1l2_sstr3_k63", "bbsome_arl6_tom1l2_sstr3_k63",
))
delivered = cell.stock(cytosol, "periciliary_sstr3_k63", U)
parts: tuple[Component, ...] = (
    TaggedSelection(receptor=tagged, sites=adaptor, occupied=selected),
    Access(pool=selected).named("tom1l2_cargo_access"),
    TaggedExit(selected=selected, primed=coat.primed, loaded=loaded, adaptor=adaptor,
               delivered=delivered, basal=coat.waiting, inactive=coat.inactive, pi=coat.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, adaptor, selected, loaded, delivered)}
