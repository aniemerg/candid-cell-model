"""PMID 19836239. Human UIF and REF coexist on mRNA. FACT recruits
UIF through SSRP1. Follow the dual-adaptor cohort of CBC-Am cargo.
Use FACT availability for transient presentation only. Keep UAP56
implicit as in l04_trex_loading. At matched NXT1 vary UIF with or
without accessible FACT for NUP98 docking. Count dual-bound cargo
in UIF, CBC, TREX and RNA totals. Only handoff consumes receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_nxf1 as export
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class UifRecruitment(Component):
    source = (
        "Assume unit-input recruitment, 1 T reversible dwell and twice "
        "the basal loading hazard with two adaptors. No measured fold."
    )
    factor: Stock = reads_amount(U)
    fact: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * fact * factor * cargo,
                 per_cycle=[move(1, cargo, dual), spend(1, factor)])
    escape = cycle(rate=release * dual,
                   per_cycle=[move(1, dual, cargo), form(1, factor)])
    handoff = cycle(rate=2 * export.loading.capture * dual * pair,
                    per_cycle=[move(1, dual, loaded), spend(1, pair), form(1, factor), form(1, scaffold)],
                    publish_extent=True)


uif, fact, dual = (
    cell.stock(nucleus, name, U) for name in
    ("free_fyttd1", "accessible_ssrp1_spt16", "uif_trex_cbc_am")
)
parts: tuple[Component, ...] = (
    Access(pool=dual).named("uif_trex_access"),
    UifRecruitment(factor=uif, fact=fact, cargo=export.trex.bound, dual=dual,
                   pair=export.pair, loaded=export.loaded, scaffold=export.trex.free),
)
start: dict[Stock, Quantity] = {uif: 1 * U, fact: 1 * U, dual: 0 * U}
