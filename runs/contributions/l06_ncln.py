"""Resolve supply to l02_nomo3.BosAssembly. Nicalin can enter any
of three BOS variants. Track each translated subunit in free, dockable
and ribosome-bound sets and free losses. The preassembled baseline
stays separate from new production in the input balance.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions import translation as tr
from runs.contributions.l02_nomo3 import nicalin, one
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ERPartnerTranslation(tr.Translation):
    source = (
        "PMID 20538592 cultured cell co-stabilization and PMID 36261522 "
        "multipass translocon. Treat successful ER insertion as part of "
        "completion. Borrow 1/(U T) loading and 1/T completion with stable "
        "templates, permissive Sec61 and implicit amino acid supply. "
        "Assembled partners protected over the short docking interval."
    )


ncln_message, ncln_busy, nomo_message, nomo_busy = (
    cell.stock(cytosol, name, U) for name in (
        "ncln_mrna", "ncln_ribosomes", "nomo1_mrna", "nomo1_ribosomes",
    )
)
parts: tuple[Component, ...] = (
    ERPartnerTranslation(message=ncln_message, free=tr.free, engaged=ncln_busy,
                         product=nicalin).named("translate_ncln"),
    ERPartnerTranslation(message=nomo_message, free=tr.free, engaged=nomo_busy,
                         product=one).named("translate_nomo1"),
    Access(pool=one).named("nomo1_access"),
    degradation(nicalin, 0.1 / T, source="Assume free lifetime ten transit times. Hepatocyte total hours do not set free loss."),
    degradation(one, 0.1 / T, source="Assume matched loss of orphan NOMO1. No isoform selectivity inferred."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ncln_message, ncln_busy, nomo_message, nomo_busy)}
