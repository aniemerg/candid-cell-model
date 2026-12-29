"""Q8IVM0. PMID 16803894 reports EGF-induced Ymer Y145/Y146
phosphorylation and association with EGFR requiring phosphotyrosine
and ubiquitin recognition. Select inhibition after c-Cbl action but
before epsin commitment. Compare AP2 capture and subsequent GGA3
sorting at matched ligand and varying CCDC50. No direct kinase
assignment or requirement for Ymer K129 ubiquitination inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_egf import receptor, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spry2 import sorted_cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class YmerRetention(Component):
    source = (
        "Use active receptor as proxy for downstream kinase activity. "
        "Assume two successive marks at unit-input 1 T each and no "
        "reset during the pulse. One activated Ymer holds one tagged "
        "surface receptor with 1 T unit capture and 2 T residence "
        "borrowed from epsin competition."
    )
    available: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=transfer * signal * available * atp,
                  per_cycle=[move(1, available, marked), move(2, atp, adp)])
    dock = cycle(rate=capture * marked * cargo,
                 per_cycle=[move(1, marked, held), spend(1, cargo)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, marked), form(1, cargo)])


available = cell.stock(cytosol, "available_ccdc50", U)
marked = cell.stock(cytosol, "ccdc50_py145_py146", U)
held = cell.stock(cytosol, "ccdc50_bound_surface_ub_egfr", U)
# Held retains two adaptor phosphates, EGFR pY1045 and the tag.
# Bulk hepatocyte CCDC50 cannot establish membrane-accessible fraction.
parts: tuple[Component, ...] = (
    YmerRetention(available=available, signal=receptor, marked=marked, cargo=sorted_cargo,
                  held=held, atp=atp_c, adp=adp_c),
    Access(pool=sorted_cargo).named("surface_ub_egfr_access"),
)
start: dict[Stock, Quantity] = {available: 0 * U, marked: 0 * U, held: 0 * U}
