"""Compare DCUN1D3 production and decay with matched initial mRNA
and variable PUM2. Count one message through free, bound, committed
and decapped states. Product is pre-localization protein only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l04_dcp2 as decay, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PumCapture(CapPartner):
    source = (
        "Reactome 99 R-HSA-8956234, PMID 18776931 and 25349211. "
        "Resolve one PUM2 site on DCUN1D3 mRNA. Use reversible binding "
        "2/(U T) and 0.5/T from CapPartner without assigning cap binding."
    )


message, factor, bound, committed, engaged, product = (
    cell.stock(cytosol, name, U) for name in (
        "dcun1d3_mrna", "free_pum2", "pum2_dcun1d3", "dcun1d3_decay_committed",
        "dcun1d3_ribosomes", "new_dcun1d3",
    )
)
translate = tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("translate_dcun1d3")


class PumDecay(Component):
    source = (
        "R-HSA-8956234 attributes lower protein output tentatively to "
        "mRNA loss. Test this hypothesis with unchanged initiation per "
        "active message. Assume bound message commits at twice the "
        "0.25/T background rate, releasing PUM2. Buffer deadenylation "
        "factors. End before myristoylation and membrane trafficking."
    )
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    basal = parameter(0.25 / T, nonnegative=True)
    accelerated = parameter(0.5 / T, nonnegative=True)
    shorten = flow(source=message, target=committed, rate=basal * message)
    release = cycle(rate=accelerated * bound,
                    per_cycle=[move(1, bound, committed), form(1, factor)], publish_extent=True)
    initiate = flow(source=free, target=engaged, rate=translate.loading * bound * free)


parts: tuple[Component, ...] = (
    translate, PumCapture(cap=message, partner=factor, occupied=bound).named("pum2_pumcapture"),
    PumDecay(message=message, bound=bound, factor=factor, committed=committed, free=tr.free, engaged=engaged),
    Access(pool=message).named("dcun1d3_access"), Access(pool=bound).named("pum2_dcun1d3_access"),
    decay.Decapping(enzyme=decay.dcp2, capped=committed, body=decay.body, cap=decay.cap).named("dcun1d3_decapping"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, factor, bound, committed, engaged, product)}
