"""CPX-2653, PMID 18794151. Human nucleoplasmic SNIP1 associates
with SkIP, THRAP3, BCLAF1 and Pinin and supports CCND1 RNA stability.
Track one available unit of each, with the four partners as matched
inventory. No measured stoichiometry or binding order inferred.
During a vulnerable nuclear interval assume occupied RNA escapes
loss until maturation. Both protected and unprotected survivors enter
the same exportable pool. Original mature inputs bypass this window.

Compare equal vulnerable CCND1 and SNIP1 with and without partner
allotments for RES assembly and eIF4E-dependent CCND1 delivery.
Count SNIP1 once per assembled unit and bound RNA in both complex
and transcript totals. No additional translation or transcription.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount
from runs.contributions.l04_hhex import incoming
from runs.contributions.l04_res import snip
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CyclinProtectionWindow(Component):
    source = "Assume 1 T maturation either way, 4 T free template lifetime as in generic message loss."
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    processing = parameter(1 / T, nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    basal = flow(source=free, target=mature, rate=processing * free)
    clear = flow(source=free, target=external("rna_fragments"), rate=loss * free, publish_total=True)
    protected = cycle(rate=processing * held,
                      per_cycle=[move(1, held, mature), form(1, regulator)], publish_extent=True)


partners, complete, free, held = (
    cell.stock(nucleus, name, U) for name in (
        "snw1_thrap3_bclaf1_pnn_sets", "snip1_skip_complex", "ccnd1_vulnerable", "ccnd1_snip1_skip",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=snip).named("snip1_access"),
    Access(pool=complete).named("snip1_skip_access"),
    Access(pool=free).named("ccnd1_vulnerable_access"),
    Access(pool=held).named("ccnd1_snip1_access"),
    # Assume 1 T assembly at unit inputs, 0.5 T RNA capture and 2 T residence.
    CapPartner(cap=partners, partner=snip, occupied=complete, association=1 / (U * T)).named("snip1_skip"),
    CapPartner(cap=free, partner=complete, occupied=held).named("snip1_ccnd1_bind"),
    CyclinProtectionWindow(free=free, held=held, mature=incoming, regulator=complete),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partners, complete, free, held)}
