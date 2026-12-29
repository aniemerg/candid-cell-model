"""Nuclear polyadenylated PROMPTs compete with NEXT for exosome.

R-HSA-9933559/9933585 and human nuclear studies PMIDs 27871484,
32075771. PABPN1 occupies the tail before recruitment. Human PAXT
proteomics (NAR 48:2518, 2020) support ZC3H3 and RBM26/27 involvement.
Resolve retention before ZC3H3-dependent decay as in that study.
Assume a functional RBM26/27 complement without assigning paralog
stoichiometry. Ordering relative to RRP6 docking is illustrative. Assume PAPOLG
and YTHDC contacts exchange rapidly and their binding is permissive.

One CBC and SRRT in every input through digestion. Count one PABPN1
from coating onwards and one PAXT from tethering until release.
Count one ZC3H3 and one RBM complement in competent and docked RNA.
At fixed PAXT compare limiting ZC3H3 for retained RNA and free PABPN1. Only docked RNA holds RRP6. PABPN1 waiting on RNA is
unavailable for the PAPOLA extension step. Assume rapid CBCA breakup
after digestion and buffered helicase work as for NEXT.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_next as short, l04_zcchc7 as spacer, l09_srrt as cap
from runs.contributions.l05_cap import CapAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PaxtTargeting(Component):
    source = "Borrow 1 T per stage at unit partners from NEXT. Assume 2 T PABPN1 residence."
    cargo: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    zc3h3: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    exosome: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    srrt: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    tether = parameter(1 / (U * U * T), nonnegative=True)
    coat = cycle(rate=bind * cargo * bridge,
                 per_cycle=[move(1, cargo, coated), spend(1, bridge)])
    detach = cycle(rate=off * coated, per_cycle=[move(1, coated, cargo), form(1, bridge)])
    assemble = cycle(
        rate=bind * coated * adaptor,
        per_cycle=[move(1, coated, tethered), spend(1, adaptor)],
        publish_extent=True,
    )
    license = cycle(
        rate=tether * tethered * zc3h3 * accessory,
        per_cycle=[move(1, tethered, competent), spend(1, zc3h3), spend(1, accessory)],
        publish_extent=True,
    )
    dock = cycle(
        rate=short.route.recruit * competent * exosome,
        per_cycle=[move(1, competent, docked), spend(1, exosome)], publish_extent=True,
    )
    digest = cycle(
        rate=short.route.clearance * docked,
        per_cycle=[move(1, docked, digested), form(1, exosome), form(1, bridge), form(1, adaptor),
                   form(1, zc3h3), form(1, accessory), form(1, cbc), form(1, srrt), form(1, remnant)],
        publish_extent=True,
    )


cargo = cell.stock(nucleus, "cbca_polyadenylated_prompt", U)
pabpn1 = cell.stock(nucleus, "free_pabpn1", U)
coated = cell.stock(nucleus, "pabpn1_cbca_prompt", U)
accessory = cell.stock(nucleus, "available_rbm26_rbm27_sets", U)
zc3h3 = cell.stock(nucleus, "free_zc3h3", U)
competent = cell.stock(nucleus, "zc3h3_paxt_prompt", U)
adaptor = cell.stock(nucleus, "active_paxt_connection", U)
tethered = cell.stock(nucleus, "paxt_pabpn1_cbca_prompt", U)
docked = cell.stock(nucleus, "exosome_paxt_pabpn1_cbca_prompt", U)
route = PaxtTargeting(
    zc3h3=zc3h3, competent=competent, cargo=cargo, bridge=pabpn1, coated=coated, accessory=accessory, adaptor=adaptor,
    tethered=tethered, exosome=spacer.rrp6, docked=docked, cbc=cap.free, srrt=cap.srrt,
    digested=short.digested, remnant=short.remnant,
)
parts: tuple[Component, ...] = (
    route, CapAccess(cap=adaptor).named("paxt_free_access"),
    CapAccess(cap=coated).named("paxt_coated_access"),
    degradation(adaptor, 0.1 / T, source="Borrow 10 T free NEXT lifetime."),
)
start: dict[Stock, Quantity] = {
    zc3h3: 1 * U, competent: 0 * U, cargo: 0 * U, pabpn1: 1 * U, adaptor: 1 * U, tethered: 0 * U, docked: 0 * U,
    coated: 0 * U, accessory: 1 * U,
}

