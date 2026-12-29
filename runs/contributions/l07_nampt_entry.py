"""Recover cytosolic NAMPT after mitosis into nuclear NAD salvage.

R-HSA-9961790. PMID 30975903 reports nuclear exclusion after mitosis
and later reentry of GFP-NAMPT in HepG2 and 3T3-L1 cells. Restrict to
redistribution of pre-existing enzyme during reentry. No export pulse
or new cell-cycle trigger assumed. Retain the single effective supply
of newly made, assembled and imported enzyme controlled by l04_bmal1.

Reassign 0.5 U from nuclear NAMPT to the postmitotic stock at fixed
PRPP and nicotinamide. Compare rapid and slow recovery of nuclear NMN
supply and SIRT1 turnover. Entry transfers one active equivalent intact.
Include both pools in NAMPT balance plus existing synthesis and loss.
Assume a short import-committed interval without cytosolic catalysis
or decay. This cohort does not represent all cytosolic NAMPT.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l12_nampt import nampt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NamptReentry(Component):
    source = (
        "PMID 30975903 establishes direction. Assume 1 T residence "
        "as for CLOCK import, with carrier capacity and transport work implicit."
    )
    returning: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    enter = flow(source=returning, target=active, rate=rate * returning, publish_total=True)


returning = cell.stock(cytosol, "postmitotic_import_committed_nampt", U)
parts: tuple[Component, ...] = (NamptReentry(returning=returning, active=nampt),)
start: dict[Stock, Quantity] = {returning: 0 * U}
