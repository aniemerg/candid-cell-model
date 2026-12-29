"""WDR91 and VPS41-bearing HOPS compete for accessible GTP-Rab7.

Compare ADRB2 arrival and WDR81-mediated lipid regulation as WDR91
varies. Count Rab7-GTP in both contacts and HOPS in recruited and
cargo-bound states. This late contact uses unpaired WDR91, distinct
from WDR81-mediated PI3K restriction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_mcc import gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps33a import site, docked, held
from runs.contributions.l09_wdr81 import w91
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabSevenContact(SkaPairing):
    source = (
        "A4D1P6 PMID 34028500 neuronal lysosome fusion, WDR91 and "
        "VPS41 competition for Rab7. Assume an accessible VPS41 site "
        "per complete HOPS and one free WDR91 per alternative contact. "
        "Borrow equal VPS33A unit encounters and 2 T residence. "
        "Protect engaged GTP-Rab7 from GAP access."
    )


class HopsHandoff(Component):
    source = (
        "Extend lysosome recruitment to existing STX7/VAMP7 endosomal "
        "cargo as a hypothesis. Assume twice basal capture for localized "
        "HOPS and Rab7 release intact at SNARE handoff. Basal capture "
        "and existing downstream fusion remain available."
    )
    recruited: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    transfer = parameter(2 / (U * T), nonnegative=True)
    commit = cycle(rate=transfer * recruited * cargo,
                   per_cycle=[move(1, cargo, engaged), spend(1, recruited), form(1, switch)],
                   publish_extent=True)


masked = cell.stock(cytosol, "wdr91_rab7a_gtp", U)
recruited = cell.stock(cytosol, "vps41_hops_rab7a_gtp", U)
parts: tuple[Component, ...] = (
    Access(pool=w91).named("wdr91_partner_access"),
    Access(pool=recruited).named("rab7_hops_access"),
    RabSevenContact(first=w91, second=gtp, pair=masked).named("wdr91_rab7_contact"),
    RabSevenContact(first=site, second=gtp, pair=recruited).named("vps41_rab7_contact"),
    HopsHandoff(recruited=recruited, cargo=docked, engaged=held, switch=gtp),
)
start: dict[Stock, Quantity] = {masked: 0 * U, recruited: 0 * U}
