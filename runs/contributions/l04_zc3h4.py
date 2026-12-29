"""Resolve restrictor loading and NEXT binding on short CBCA cargo.

R-HSA-9930059 and R-HSA-9935282. Human work in PMID 37329883
supports functional ZC3H4 contacts with WDR82 and ARS2. Rouvière
et al. (PII S1097276523003842) support connection to NEXT. Assume
one of each per terminated RNA. Keep WDR82 through digestion as in
R-HSA-9935290 despite omission from R-HSA-9935282. Chromatin steps
are upstream. Do not reassign productive Pol II termination.

At matched short RNA compare 0.1 and 1 U WDR82. Follow NEXT access
by ZC3H18 and exosome availability for spacer turnover. WDR82 plus
restricted plus tethered plus docked conserves WDR82. Free plus restricted plus tethered plus
docked conserves ZC3H4. Each supplied CBCA cargo already contains one
CBC and one SRRT. Debit them from the free pools for a fixed budget.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_next as disposal, l04_zcchc7 as spacer, l09_srrt as cap
from runs.nuclear_inventory import cell, nucleus


class RestrictorTargeting(Component):
    source = (
        "R-HSA-9930059. Borrow 1/T unit encounters and 1 T digestion "
        "delay from ZC3H18. Pool formation of restrictor with CBCA binding."
    )
    cargo: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    wdr82: Stock = reads_amount(U)
    restricted: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    exosome: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    srrt: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    clearance = parameter(1 / T, nonnegative=True)
    restrict = cycle(
        rate=capture * cargo * bridge * wdr82,
        per_cycle=[spend(1, cargo), spend(1, bridge), spend(1, wdr82), form(1, restricted)],
    )
    handoff = cycle(
        rate=recruitment * restricted * adaptor,
        per_cycle=[spend(1, restricted), spend(1, adaptor), form(1, tethered)],
        publish_extent=True,
    )
    dock = cycle(
        rate=binding * tethered * exosome,
        per_cycle=[spend(1, tethered), spend(1, exosome), form(1, docked)],
        publish_extent=True,
    )
    digest = cycle(
        rate=clearance * docked,
        per_cycle=[spend(1, docked), form(1, exosome), form(1, bridge), form(1, adaptor),
                   form(1, cbc), form(1, srrt), form(1, digested), form(1, remnant), form(1, wdr82)],
        publish_extent=True,
    )


cargo = cell.stock(nucleus, "cbca_early_terminated_rna", U)
bridge = cell.stock(nucleus, "available_zc3h4", U)
wdr82 = cell.stock(nucleus, "available_wdr82", U)
restricted = cell.stock(nucleus, "zc3h4_wdr82_cbca_rna", U)
tethered = cell.stock(nucleus, "next_zc3h4_cbca_rna", U)
docked = cell.stock(nucleus, "exosome_next_zc3h4_cbca_rna", U)
route = RestrictorTargeting(
    cargo=cargo, bridge=bridge, wdr82=wdr82, restricted=restricted,
    adaptor=disposal.adaptor, tethered=tethered, exosome=spacer.rrp6,
    docked=docked, cbc=cap.free, srrt=cap.srrt, digested=disposal.digested, remnant=disposal.remnant,
)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {
    cargo: 0 * U, bridge: 1 * U, wdr82: 1 * U, restricted: 0 * U, tethered: 0 * U, docked: 0 * U,
}
