"""PMID 33376131. Human cell data support FAM47E association with
PRMT5, increased stability and retained WDR77 association. Transfer
only the stability effect to unprimed nuclear PRMT5:WDR77. Assume
one protective allotment per site equivalent, lost on kinase capture.
No direct WDR77 binding, altered kinase affinity or catalytic gain
inferred. Ignore finer details of chromatin localization.

Compare free PRMT5 loss and CDK4 recruitment at equal assembled sites
with and without FAM47E. Count protected in PRMT5, WDR77 and FAM47E
totals. Existing CDK4 activation and methyl transfers remain unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_h3r8 as writer
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ProtectedHandoff(Component):
    source = "Retain free site capture at 1/(U T). Bound sites escape 0.1/T free turnover."
    protected: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    handoff = cycle(rate=capture * protected * kinase,
                    per_cycle=[move(1, protected, product), spend(1, kinase), form(1, factor)],
                    publish_extent=True)


factor = cell.stock(nucleus, "available_fam47e", U)
protected = cell.stock(nucleus, "fam47e_prmt5_wdr77", U)
parts: tuple[Component, ...] = (
    # Assume 1 T capture at unit partner and 2 T residence as for CDK4.
    CapPartner(cap=writer.scaffold, partner=factor, occupied=protected,
               association=1 / (U * T)).named("fam47e_prmt5_capture"),
    Access(pool=protected).named("fam47e_prmt5_access"),
    ProtectedHandoff(protected=protected, factor=factor, kinase=writer.kinase, product=writer.intermediate),
)
start: dict[Stock, Quantity] = {factor: 0 * U, protected: 0 * U}
