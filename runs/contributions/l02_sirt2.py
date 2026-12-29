"""A supplied chromatin-accessible SIRT2 cohort at mitotic entry.

PMID 16648462 supports H4K16 preference during mitosis. Q8IXJ6
530009 (IEA) and 529945 (NOT, IDA on isoform 5). Explicitly exclude
isoform 5 from this active cohort. No automatic cell-cycle transition.
One shared NAD consumed per site, one nicotinamide and one acetyl-ADPR
produced. Existing H4 writers can reuse the freed histone.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l07_sirt1 as s
from runs.contributions.l07_h4 import h4k16_ac, h4k16_free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class MitoticErasure(s.H4K16Turnover):
    source = "Q8IXJ6 GO:0046970. Assume parity with synthetic SIRT1 rate 0.5/(U² T)."


class HistoneDonorAccess(Component):
    source = "Assume proportional sharing up to four unit enzyme requests at unit substrates."
    pool: Stock = reads_amount(U)
    limit = parameter(2 * U / T, nonnegative=True)
    allocation = share(pool, capacity=limit, grant=proportional)


active = cell.stock(nucleus, "mitotic_sirt2", U)
turnover = MitoticErasure(enzyme=active, modified=h4k16_ac, available=h4k16_free,
                          cofactor=s.nad, released=s.nicotinamide, acetyl_product=s.acetyl_adpr)
parts: tuple[Component, ...] = (
    turnover,
    HistoneDonorAccess(pool=h4k16_ac).named("h4k16_ac_access"),
    HistoneDonorAccess(pool=s.nad).named("h4_nad_access"),
    synthesis(active, 0 * U / T, source="Optional entry pulse, no continuous import."),
    degradation(active, 0.1 / T, source="Assume loss of accessible activity over 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
