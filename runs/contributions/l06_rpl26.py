"""Conditional responsive TP53 transcript pulse. Compare SFN promoter
occupancy with equal message and varying extraribosomal RPL26. Count
one message per bound factor, one ribosome per engagement and four
translated chains per competent p53 set. ER 60S retains structural RPL26.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l07_jup import p53
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class P53Start(Component):
    source = (
        "P61254 PMC2947767 human TP53 untranslated-region interaction "
        "supports RPL26-enhanced translation. Assume a twofold loading "
        "increase on competent messages and equal completion rates. "
        "Borrow 1/(U T) binding and 0.5/T release. Close the extra "
        "protein cohort. PMID 29449567 hepatocyte half-lives 107.751 "
        "and 111.653 h do not distinguish free from structural RPL26."
    )
    factor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * factor * template,
                 per_cycle=[move(1, template, bound), spend(1, factor)])
    unbind = cycle(rate=release * bound, per_cycle=[move(1, bound, template), form(1, factor)])
    initiate = flow(source=free, target=engaged,
                    rate=loading * gain * free * bound, publish_total=True)
    # Assume permissive stabilization and nuclear import on tetramer formation.
    pair = cycle(rate=pairing * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])
    import_set = cycle(rate=pairing * dimer * dimer,
                       per_cycle=[spend(2, dimer), form(1, competent)], publish_extent=True)


factor, message, bound, engaged, chain, dimer = (
    cell.stock(cytosol, name, U) for name in (
        "free_rpl26", "tp53_mrna", "rpl26_tp53_mrna", "tp53_ribosomes", "p53_chain", "p53_dimer",
    )
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("tp53_translation"),
    P53Start(factor=factor, template=message, bound=bound, free=tr.free, engaged=engaged,
             chain=chain, dimer=dimer, competent=p53),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, message, bound, engaged, chain, dimer)}
