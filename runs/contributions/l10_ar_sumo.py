"""First modification of ligand-occupied nuclear androgen receptor.

Compare ARA54 recruitment at equal AR input and different SENP1 levels.
Track the first ubiquitin or SUMO tag per encounter. SUMO removal returns
unmarked receptor to competition. Counting only this route to RNF6 is
a short-pulse approximation, not evidence of incompatible acceptor sites.
Count AR in free, SUMO, ubiquitin and ARA54 states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_rnf6 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias1 import pias1
from runs.contributions.l10_senp import senp1
from runs.nuclear_inventory import cell, nucleus


class ArModification(Component):
    source = (
        "Reactome R-HSA-4090390 selects PIAS1 as one alternative E3. "
        "PMID 19116244 supports preferential hormone-bound AR modification "
        "and SENP1-dependent reversal. Resolve one SUMO1 per nuclear "
        "client. Borrow 1 U/T transfer and 0.5 U/T editing at unit inputs "
        "from l10_pias1 and l10_rxra. No uniform transcriptional response "
        "assumed given gene-specific effects in PMID 24981513."
    )
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    editing = parameter(0.5 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * receptor * donor,
                per_cycle=[move(1, receptor, marked), move(1, donor, spent)],
                publish_extent=True)
    release = cycle(rate=editing * protease * marked,
                    per_cycle=[move(1, marked, receptor), form(1, sumo)])


marked = cell.stock(nucleus, "sumo1_androgen_receptor", U)
modification = ArModification(receptor=client, marked=marked, ligase=pias1,
                              protease=senp1, donor=charged, spent=free, sumo=released)
parts: tuple[Component, ...] = (modification, Access(pool=client).named("nuclear_ar_access"))
start: dict[Stock, Quantity] = {marked: 0 * U}
