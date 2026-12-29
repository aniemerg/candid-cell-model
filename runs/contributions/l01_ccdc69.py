"""Anaphase. PMID 20962590 supports CCDC69 binding to Aurora B
and midzone localization. PMID 20451386 identifies S710-dependent
14-3-3 binding to MKLP1, inhibited by S708 phosphorylation.
Vary midzone sites at matched KLHL13 and S710-marked MKLP1 tails.
Compare available YWHAB for RNA contacts. Count the kinase tag in
both spindle pools and two phosphates on each released dual-mark tail.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_brf1_ywhab import AdaptorProtection, ywhab
from runs.contributions.l09_klhl13 import spindle
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MidzoneMark(Component):
    source = (
        "Assume tagged spindle kinase remains competent when scaffolded "
        "with CPC partners permissive. Borrow TPX2:AURKA 1 T unit "
        "capture, 2 T residence and unit-stock transfer. Assume bound "
        "tails must first release 14-3-3. Ignore phosphatases over pulse."
    )
    site: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * site * kinase, per_cycle=[move(1, kinase, local), spend(1, site)])
    leave = cycle(rate=release * local, per_cycle=[move(1, local, kinase), form(1, site)])
    mark = cycle(rate=activity * local * tail * atp,
                 per_cycle=[move(1, tail, dual), move(1, atp, adp)], publish_extent=True)


class TailContact(AdaptorProtection):
    source = "Use YWHAB as family proxy with BRF1 1 T unit capture and 2 T residence per accessible tail."


site, local, tail, held, dual = (
    cell.stock(cytosol, name, U) for name in (
        "midzone_ccdc69", "ccdc69_tagged_aurkb", "mklp1_p710", "ywhab_mklp1_p710", "mklp1_p708_p710",
    )
)
parts: tuple[Component, ...] = (
    MidzoneMark(site=site, kinase=spindle, local=local, tail=tail, dual=dual, atp=atp_c, adp=adp_c),
    Access(pool=tail).named("mklp1_tail_access"),
    TailContact(available=ywhab, substrate=tail, protected=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, local, tail, held, dual)}
