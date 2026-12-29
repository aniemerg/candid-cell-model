"""BDP1 completes TFIIIB on existing tRNA template equivalents.

A6H8Y1 IDA 5192 and PMID 28743884 support BDP1-dependent initiation.
The 2.7 angstrom human Brf2-TBP-Bdp1-DNA structure and assembly assays
motivate a promoter-bound state. Assume a corresponding Brf1 complex
on type 2 tRNA templates. doi:10.1038/s41586-025-09093-w distinguishes
the human promoter classes. No Brf2 kinetic constants are transferred.

Treat the reference 1 U of available templates as already loaded.
To model limitation, move 1 U from template to incomplete at the start
and compare 0.2 and 1 U free BDP1. Keep the sum of incomplete, template
and engaged fixed. Each of the latter two retains one BDP1 through Pol III
reuse, assuming no TFIIIB dissociation during the short interval. The
original Pol III cycle still gates access and returns the loaded template.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pol3 import template
from runs.nuclear_inventory import cell, nucleus


class TfiiibLoading(Component):
    source = (
        "A6H8Y1 GO:0000126. Assume Brf1 and TBP are prebound and 1 T "
        "assembly at unit input, twice the assumed Pol III completion time."
    )
    partial: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    load = cycle(
        rate=assembly * partial * factor,
        per_cycle=[spend(1, partial), spend(1, factor), form(1, ready)],
        publish_extent=True,
    )


incomplete = cell.stock(nucleus, "bdp1_vacant_trna_templates", U)
bdp1 = cell.stock(nucleus, "free_bdp1", U)
start: dict[Stock, Quantity] = {incomplete: 0 * U, bdp1: 1 * U}
loading = TfiiibLoading(partial=incomplete, factor=bdp1, ready=template)
supply = pt.synthesis(bdp1, 0.05 * U / T, source="Assume supply balances loss at 1 U free.")
loss = pt.degradation(bdp1, 0.05 / T, source="Illustrative mean free lifetime of 20 T.")
parts: tuple[Component, ...] = (
    loading, supply, loss, RemodelerAccess(pool=bdp1).named("bdp1_access"),
)
