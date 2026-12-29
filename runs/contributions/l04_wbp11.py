"""PMID 31874114, human intron retention and TUBGCP6 expression.
Pool WBP11-sensitive introns into one completion competing with
retention. No fate assigned to retained RNA over this short pulse.
Assume rapid export of correctly spliced template.

Human gamma-TuRC structure doi:10.1016/j.cell.2019.12.007 and
PMID 38609661. One GCP6 joins a supplied complement containing
14 gamma-tubulins plus remaining partners. Count recruitable and
localized stocks in gamma units as in BRSK1. Include NME7 rings
at 14 each. Vary WBP11 for ribosome use and BRSK1 recruitment at
matched precursor and complementary sets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr, l05_brsk1 as centrosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Gcp6Supply(Component):
    source = (
        "Assume 1 T mean completion at unit available factor versus "
        "2 T for retention, then 1 T ring assembly at unit complement."
    )
    factor: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    gcp6: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    processing = parameter(1 / (U * T), nonnegative=True)
    stall = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    mature = flow(source=pre, target=message, rate=processing * factor * pre)
    retain = flow(source=pre, target=retained, rate=stall * pre)
    finish = cycle(rate=assembly * rest * gcp6,
                   per_cycle=[spend(1, rest), spend(1, gcp6), form(14, gamma)], publish_extent=True)


factor, pre, retained = (
    cell.stock(nucleus, n, U) for n in ("available_wbp11", "tubgcp6_pre", "tubgcp6_retained")
)
message, busy, gcp6, rest = (
    cell.stock(cytosol, n, U) for n in
    ("tubgcp6_mrna", "tubgcp6_ribosomes", "free_tubgcp6", "gamma_turc_sets_without_gcp6")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("tubgcp6_pre_access"),
    Gcp6Supply(factor=factor, pre=pre, message=message, retained=retained,
               gcp6=gcp6, rest=rest, gamma=centrosome.gamma),
    # Assume roughly five ACTB elongation intervals and stable template.
    tr.Translation(message=message, free=tr.free, engaged=busy, product=gcp6,
                   turnover=0.2 / T).named("tubgcp6_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, pre, retained, message, busy, gcp6, rest)}
