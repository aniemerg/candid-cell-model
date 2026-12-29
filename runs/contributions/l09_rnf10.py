"""Conditional rescue of isolated initiating 40S without a 60S.

Q8N5U6. PMID 39609413 links RNF10-mediated RPS3 monoubiquitination
and half-mer resolution. Mol Cell PII S1097276519309542 supports
G3BP1-family/USP10 removal of RPS3 marks and small-subunit rescue.
Assume this sequence on an explicit extra half-mer pulse. Exclude
elongating 80S stalls, whose 40S already counts in l06_rqc.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_granule import usp_pair
from runs.contributions.l05_processome import mature
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HalfMerRescue(Component):
    source = (
        "Use UBE2D as a replaceable single-Ub donor. Lump RPS3 "
        "marking and release from message. Assume 1 T transfer at "
        "unit partners as in l09_klhdc10. Assume G3BP1–USP10 clears "
        "one mark at the same unit scale, water buffered. No new "
        "translation products or RNA synthesis in either step."
    )
    stalled: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    reusable: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    writing = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=writing * stalled * ligase * charged,
                    per_cycle=[move(1, stalled, marked), move(1, charged, free)],
                    publish_extent=True)
    rescue = cycle(rate=removal * editor * marked,
                   per_cycle=[move(1, marked, reusable), form(1, ub)], publish_extent=True)


active = cell.stock(cytosol, "active_rnf10", U)
stalled = cell.stock(cytosol, "half_mer_initiating_40s", U)
marked = cell.stock(cytosol, "released_40s_rps3_ub", U)
route = HalfMerRescue(stalled=stalled, marked=marked, reusable=mature, ligase=active,
                      charged=charged, free=e2, editor=usp_pair, ub=ubiquitin)
parts: tuple[Component, ...] = (
    route,
    # Programmed loss of the marked subunit in l09_rnf10_40s competes with
    # the USP10 rescue above for the same marked pool.
    Access(pool=marked).named("l09_released_40s_rps3_ub_access"),
    synthesis(active, 0.05 * U / T, source="Assume matching ZNF598 supply."),
    degradation(active, 0.05 / T, source="Borrow 20 T ZNF598 lifetime."),
)
# Supply G3BP1–USP10 and Ub to compare RSK capture of recovered 40S.
# Count marked in both Ub and small subunit totals.
start: dict[Stock, Quantity] = {active: 1 * U, stalled: 0 * U, marked: 0 * U}
