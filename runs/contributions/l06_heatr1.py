"""HEATR1 supplies a common UTP-A cohort. At fixed scaffold and
UTP15, mobilizing WDR43 onto Pol II promoter RNA should favor the
UTP15-first branch and leave particles waiting for WDR43. Both orders
require one of each before WDR75. Count one HEATR1 per set thereafter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l05_utp15 as u, l06_wdr75 as w
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class HeatrAssembly(Component):
    source = (
        "Q9H583 PMID 34516797 human SSU structures and CPX-2450. "
        "Assume HEATR1 incorporated before WDR43 and UTP15 in this "
        "cohort. Let either arrive first using the existing 4/(U T) "
        "WDR43 and UTP15 coefficients. No affinity preference assumed."
    )
    protein: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    wdr43: Stock = reads_amount(U)
    utp15: Stock = reads_amount(U)
    with_wdr: Stock = reads_amount(U)
    with_utp: Stock = reads_amount(U)
    binding = parameter(4 / (U * T), nonnegative=True)
    prime = cycle(rate=binding * partial * protein,
                  per_cycle=[move(1, partial, primed), spend(1, protein)])
    wdr_first = cycle(rate=binding * primed * wdr43,
                      per_cycle=[move(1, primed, with_wdr), spend(1, wdr43)], publish_extent=True)
    utp_first = cycle(rate=binding * primed * utp15,
                      per_cycle=[move(1, primed, with_utp), spend(1, utp15)], publish_extent=True)


free, partial, primed = (
    cell.stock(nucleus, name, U) for name in (
        "free_heatr1", "ssu_before_heatr1_wdr43_utp15_wdr75", "ssu_before_wdr43_utp15_wdr75",
    )
)
parts: tuple[Component, ...] = (
    HeatrAssembly(protein=free, partial=partial, primed=primed, wdr43=w.wdr43, utp15=u.free,
                  with_wdr=u.early, with_utp=w.early),
    Access(pool=free).named("heatr1_access"),
    Access(pool=primed).named("heatr1_primed_access"),
    synthesis(free, 0 * U / T, source="Optional HEATR1 nuclear supply."),
    degradation(free, 0.1 / T, source="Borrow free UTP15 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, partial, primed)}


# HEATR1 (UniProt Q9H583, GO:0032040) supplies the nucleus pool read by HeatrAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_heatr1 = measured_lifetime("HEATR1", free)
parts = life_heatr1.renew(parts)
start.update(life_heatr1.start)
expression_birth = expression_sources.replace_supply(
    parts, "HEATR1", life_heatr1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
