"""PMID 10749975 and PMC2762042. Human spermatocyte interaction
and TLE4 reporter results motivate the proposed sequestration
mechanism. Conditional male germ-cell pulse only. Resolve competing
3' sites in the inclusion-eligible subset. Hold other exon choices
outside it. A shared TRA2B pool links TLE4-B selection to SMN2
inclusion. TLE4-T promotion by free RBMY represents net activation,
not necessarily direct RNA binding. Do not infer protein activity.

At fixed TRA2B vary RBMY. Count precursor plus T and B products.
The heterodimer holds one of each factor outside both splice choices.
No new factor supply or loss over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_rbmx import tra2b
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Tle4Choice(Component):
    source = (
        "Assume low RNA load and rapid factor return. Use equal 1 T "
        "selection at unit regulator to isolate the availability effect."
    )
    pre: Stock = reads_amount(U)
    rbmy: Stock = reads_amount(U)
    tra: Stock = reads_amount(U)
    testis: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    selection = parameter(1 / (U * T), nonnegative=True)
    use_t = flow(source=pre, target=testis, rate=selection * pre * rbmy, publish_total=True)
    use_b = flow(source=pre, target=alternative, rate=selection * pre * tra, publish_total=True)


rbmy, held, pre, testis, alternative = states = tuple(
    cell.stock(nucleus, key, U)
    for key in ("available_rbmy1a1", "rbmy_tra2b", "tle4_inclusion_eligible", "tle4_t", "tle4_b")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("tle4_site_access"),
    # Assume binding precedes most splice choices at unit input,
    # borrowing CapPartner 0.5 T encounter and 2 T residence.
    CapPartner(cap=rbmy, partner=tra2b, occupied=held).named("rbmy_sequestration"),
    Tle4Choice(pre=pre, rbmy=rbmy, tra=tra2b, testis=testis, alternative=alternative),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
