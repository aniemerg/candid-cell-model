"""Compare RTCB ligation and YARS1 supply during a TSEN pulse.
Count phosphorylated pairs separately from eligible pairs and ligated RNA.
No irreversible loss inferred from temporary exclusion from RTCB.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l07_rtcb import pairs
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ExonPhosphorylation(Component):
    source = (
        "Q92989 PMID 17495927 human CLP1 kinase on 3-prime tRNA exons. "
        "Use RNA evidence here. RHEA:15669 describes DNA. Resolve the "
        "fraction accessible before RTCB joins a 5-prime hydroxyl. Assume "
        "rapid nuclear ATP exchange, no dephosphorylation during pulse, "
        "2/T access and RTCB-like 1/(U^2 T) coefficient."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * active * substrate * atp,
                     per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(nucleus, "active_clp1", U)
marked = cell.stock(nucleus, "tyr_exon_pairs_5p", U)
parts: tuple[Component, ...] = (
    ExonPhosphorylation(active=active, substrate=pairs, product=marked, atp=atp_c, adp=adp_c),
    synthesis(active, 0.025 * U / T, source="Assume import matching RTCB."),
    degradation(active, 0.1 / T, source="Borrow RTCB 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, marked: 0 * U}
