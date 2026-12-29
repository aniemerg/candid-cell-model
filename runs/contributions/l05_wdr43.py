"""Q15061. Transfer the promoter RNA and P-TEFb release mechanism
of embryonic stem cells (PMID 31128943) to an optional human
nucleoplasmic pulse. Use one promoter-associated noncoding RNA
footprint per recruited WDR43. Assume that population can mobilize
the existing 7SK-bound CDK9:T2b subset without consuming its RNA.
No T2b specificity inferred. Keep basal 7SK release and the existing
Pol II reaction intact.

At fixed 7SK and WDR43 vary RNA footprints for available P-TEFb,
productive Pol II and WDR75 precursor assembly. Count bound WDR43
in both RNA and WDR43 totals. Return one kinase and capped core
per displacement. No new Pol II or kinase molecules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_mepce as sk
from runs.contributions.l06_wdr75 import wdr43
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Wdr43Release(Component):
    source = (
        "Assume 7SK-like 1 T unit-input capture and 2 T residence. "
        "At 1 U recruited WDR43 double basal kinase release."
    )
    factor: Stock = reads_amount(U)
    footprint: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    mobilization = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=on * factor * footprint, per_cycle=[move(1, factor, bound), spend(1, footprint)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, factor), form(1, footprint)])
    release = cycle(rate=mobilization * bound * occupied,
                    per_cycle=[move(1, occupied, core), form(1, kinase)], publish_extent=True)


footprint = cell.stock(nucleus, "promoter_rna_wdr43_sites", U)
bound = cell.stock(nucleus, "promoter_rna_wdr43", U)
parts: tuple[Component, ...] = (
    Wdr43Release(factor=wdr43, footprint=footprint, bound=bound,
                 occupied=sk.occupied, core=sk.core, kinase=sk.active_t2b),
    Access(pool=wdr43).named("wdr43_access"),
    Access(pool=sk.occupied).named("sequestered_t2b_access"),
    synthesis(wdr43, 0 * U / T, source="Optional arrival into mobile nuclear pool."),
    degradation(wdr43, 0.1 / T, source="Borrow free UTP15 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {footprint: 0 * U, bound: 0 * U}
