"""Follow insulin through IRS1, PI3K and AKT1 back to endosomal INSR.
Compare receptor recycling at equal uptake with and without AKT1.
Each modified PTP1B retains one phosphate until loss. Other clients
retain access to the unmarked ER cohort only during this insulin pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_ptpn1 import active, inhibited
from runs.protein_turnover import degradation


class InsulinPhosphataseFeedback(Component):
    source = (
        "PMID 11579209 direct Akt transfer to PTP1B Ser50, insulin "
        "response in HepG2 and reduced receptor dephosphorylation in "
        "NIH-3T3(IR). Choose AKT1 with access to the cytosolic face "
        "of ER, unit-input transfer as for eIF4B. Use receptor-specific "
        "direction despite PMID 10480872 CLK results on other substrates. "
        "Assume marked cohort stays at receptor contacts and neglect "
        "reversal within pulse. Liver copy numbers cannot set this fraction."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * donor,
                 per_cycle=[move(1, plain, modified), move(1, donor, spent)], publish_extent=True)


parts: tuple[Component, ...] = (
    Access(pool=active).named("ptpn1_mark_or_retire"),
    InsulinPhosphataseFeedback(kinase=akt, plain=active, modified=inhibited, donor=atp_c, spent=adp_c),
    degradation(inhibited, 0.1 / T, source="Match unmodified ER PTP1B 10 T lifetime."),
)
start: dict[Stock, Quantity] = {}
