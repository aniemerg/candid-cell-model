"""At matched INSR and Rab5 pulses, more hepatic PI3K-C2gamma
diverts early endosomal PI4P from Sac2 to INPP4A substrate.
One ATP adds one lipid phosphate. INPP4A subsequently removes
the 4-phosphate while retaining the new 3-phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_insr import active as insr
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_inpp4a import substrate
from runs.contributions.l11_inpp5f import early, internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticEndosomalKinase(Component):
    source = (
        "O75747 RHEA:18373. PMID 26100075 mouse liver insulin-linked "
        "Rab5 recruitment. Assume multiplicative occupancy at unit "
        "INSR and early membrane midpoints, with early membrane as "
        "Rab5-GTP proxy. Ignore partner depletion. Assume maximal "
        "1/T fractional use at unit enzyme and ATP, rapid ATP access."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _local = enzyme * signal / (signal + 1 * U) * early / (early + 1 * U)
    mark = cycle(rate=activity * _local * four * atp,
                 per_cycle=[move(1, four, pair), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "recruitable_pik3c2g", U)
route = HepaticEndosomalKinase(enzyme=active, signal=insr, early=early, four=internal,
                               pair=substrate, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route, Access(pool=internal).named("early_endosomal_pi4p_access"),
    synthesis(active, 0 * U / T, source="Optional hepatic pulse only."),
    degradation(active, 0.05 / T, source="Borrow illustrative Sac2 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
