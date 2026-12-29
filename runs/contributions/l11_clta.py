"""Load optional CLTA triskelia and partition mitotic TACC3.
Compare exchangeable CLTB coat access and protected attachments as
CLTA translation varies. Count one heavy trimer in each loading state
and three CLTA per complete, ready or linked scaffold in this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l01_bridge import scaffold
from runs.contributions.l01_cltb import tacc3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LightChainLoading(Component):
    source = (
        "PMID 16968737 three light chains per heavy trimer, PMID "
        "21297582 mitotic TACC3-clathrin-CKAP5 association. Select "
        "all-A light chains for l01_bridge and one eligible TACC3 per "
        "triskelion as an effective unit. Assume independent loading "
        "at 1/(U T) per vacancy and l01_cltb unit recruitment. "
        "Resolve only the fully occupied increment. Keep preassembled "
        "and newly loaded sets stable during the mitotic pulse."
    )
    light: Stock = reads_amount(U)
    hub: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=3 * loading * hub * light, per_cycle=[move(1, hub, single), spend(1, light)])
    second = cycle(rate=2 * loading * single * light, per_cycle=[move(1, single, double), spend(1, light)])
    third = cycle(rate=loading * double * light, per_cycle=[move(1, double, full), spend(1, light)])
    recruit = cycle(rate=capture * full * eligible,
                    per_cycle=[move(1, full, ready), spend(1, eligible)], publish_extent=True)


message, inactive, engaged, light, hub, single, double, full = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "clta_mrna", "inactive_clta_mrna", "clta_ribosomes", "available_clta",
        "available_cltc_trimer", "cltc_one_clta", "cltc_two_clta", "cltc_three_clta",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("clta_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=light).named("translate_clta"),
    Access(pool=light).named("clta_loading_access"),
    Access(pool=tacc3).named("mitotic_tacc3_access"),
    # l11_mixed_triskelion loads CLTB onto these partly filled hubs beside
    # the homogeneous steps here. One policy each, owned with the stocks.
    Access(pool=single).named("cltc_one_clta_access"),
    Access(pool=double).named("cltc_two_clta_access"),
    # TACC3 recruitment to the mitotic bridge and coat entry
    # (l11b_clta_coat) both draw on the finished CLTA triskelion.
    Access(pool=full).named("cltc_three_clta_access"),
    LightChainLoading(light=light, hub=hub, single=single, double=double, full=full,
                      eligible=tacc3, ready=scaffold),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
