"""Replenish DLG4 after ABHD17B releases NR2B.

Compare receptor retention during a distal pulse with fixed ABHD17B
and varying ZDHHC15. Include the Golgi intermediate in total DLG4.
Each round trip converts two palmitoyl-CoA to two CoA plus two free
palmitates, with one chain on mono and two on the returned scaffold.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l11_abhd17b import free
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScaffoldReturn(Component):
    source = (
        "Q96MV8 RHEA:36683. PMID 31189538 links zDHHC15 to PSD-95 "
        "palmitoylation and dendritic delivery in rat hippocampal "
        "neurons. Assume human Golgi access only after complete "
        "deacylation. Model two equivalent independent sites as in "
        "l11_abhd17b, with rapid delivery to the mobile competent "
        "pool after the second transfer. Assume 0.25/T per vacant "
        "site at unit enzyme and donor, matching illustrative loss."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    first = cycle(rate=2 * transfer * enzyme * donor * bare,
                  per_cycle=[move(1, bare, mono), move(1, donor, coa)], publish_extent=True)
    second = cycle(rate=transfer * enzyme * donor * mono,
                   per_cycle=[move(1, mono, loaded), move(1, donor, coa)], publish_extent=True)


active = cell.stock(cytosol, "active_golgi_zdhhc15", U)
mono = cell.stock(cytosol, "golgi_monoacyl_dlg4", U)
parts: tuple[Component, ...] = (
    ScaffoldReturn(enzyme=active, bare=free, mono=mono, loaded=dlg4, donor=acyl_c, coa=coa),
    synthesis(active, 0.1 * U / T, source="Illustrative steady renewal at unit abundance."),
    degradation(active, 0.1 / T, source="Borrow 10 T membrane lifetime from ABHD17B."),
)
start: dict[Stock, Quantity] = {active: 1 * U, mono: 0 * U}
