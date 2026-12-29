"""MAR04257, RHEA:22861. At fixed NAPRT and QPRT input, compare
NADSYN1 delivery and NMNAT1 capture with and without this branch.
Assume rapid pore exchange with the existing nuclear NaMN pool.
Each NaAD accepts one adenylate from ATP and releases one PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05_nmnat2 import active
from runs.contributions.l06_nadsyn1 import naad
from runs.contributions.l06_nudt12 import released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nmnat1 import namn


class GolgiNaadSupply(Component):
    source = (
        "Q9BZQ4 PMID 16118205 Tables 1-2. Human recombinant Km ATP "
        "204 µM and NMN 32 µM at l05_nmnat2 scale of 100 µM/U. "
        "Represent NMN preference by assumed tenfold higher NaMN Km. "
        "Use only residual NMN-free capacity of the existing 1/T salvage "
        "law, neglecting displacement of NMN by dilute NaMN. Buffered "
        "Mg and H+, low PPi, no reverse flux."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    amide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = enzyme * donor / (2.04 * U + donor) * (0.32 * U) / (0.32 * U + amide)
    transfer = cycle(
        rate=turnover * _available * acid / (3.2 * U + acid),
        per_cycle=[spend(1, donor), spend(1, acid), form(1, product), form(1, diphosphate)],
        publish_extent=True,
    )


reaction = GolgiNaadSupply(enzyme=active, donor=atp_c, acid=namn, amide=released,
                           product=naad, diphosphate=ppi)
parts: tuple[Component, ...] = (reaction, Access(pool=namn).named("nucleocytosolic_namn_access"))
start: dict[Stock, Quantity] = {}
