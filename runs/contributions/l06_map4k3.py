"""At fixed TRIP6 and marked MOB1, vary MAP4K3 and follow YAP1
available to PDLIM7 and TJP2. Include primed and active LATS1 in
both MOB1 and LATS1 totals. Two phosphates retained per activated
kinase in addition to the pre-existing MOB1 mark.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_trip6 import paired
from runs.contributions.l01_pdlim7 import yap
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HippoRelay(Component):
    source = (
        "Q8IVH8 PMID 26437443 MAP4K family LATS activation assays, "
        "PMID 17974916 YAP phosphorylation and cytoplasmic retention. "
        "Select MOB1-bound LATS1. Resolve hydrophobic motif transfer "
        "then effective activation-loop autophosphorylation. Assume "
        "stable marked pairs, permissive 14-3-3 and no S127 reversal "
        "during the pulse. Borrow 1 T unit transfers from PDLIM7."
    )
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    yap: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U*U*T), nonnegative=True)
    auto = parameter(1 / (U*T), nonnegative=True)
    prime = cycle(rate=transfer * kinase * pair * atp,
                  per_cycle=[move(1, pair, primed), move(1, atp, adp)])
    activate = cycle(rate=auto * primed * atp,
                     per_cycle=[move(1, primed, active), move(1, atp, adp)])
    retain = cycle(rate=transfer * active * yap * atp,
                   per_cycle=[move(1, yap, retained), move(1, atp, adp)], publish_extent=True)


kinase, primed, active, retained = (cell.stock(cytosol, name, U) for name in
                                    ("active_map4k3", "hm_lats1_mob1", "active_lats1_mob1", "yap1_ps127"))
parts: tuple[Component, ...] = (
    synthesis(kinase, 0 * U/T, source="Optional activated MAP4K3 delivery."),
    degradation(kinase, 0.1/T, source="Assume 10 T active kinase lifetime."),
    Access(pool=paired).named("lats1_mob1_access"),
    HippoRelay(kinase=kinase, pair=paired, primed=primed, active=active,
               yap=yap, retained=retained, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, primed, active, retained)}
