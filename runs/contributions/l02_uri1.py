"""CPX-6144, PMID 31738558. Resolve the three URI1 branch proteins
not shared with canonical prefoldin. Use one of each by the proposed
heterohexamer with ASDURF. WDR92 and any remaining non-PFD partners
are implicit allotments on supplied URI1. R2TP, ASDURF and PFDN2/6
join downstream via l02_r2tp_paq, l09_asdurf and l02_paq.

Replace preloaded remaining with the three chains. At matched R2TP,
shared subunits and canonical complements vary UXT and follow U5
maturation versus ACTB capture. Count one URI1 and PDRG1 in partial,
one of each from remaining through all PAQosome-bound states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l02_r2tp_paq import remaining
from runs.contributions.l09_asdurf import Complementation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UriSubunitLoading(Complementation):
    source = (
        "Assume successive 1 T unit encounters as for ASDURF. "
        "Partial represents matched stock only. No claim of a "
        "stable isolated URI1:PDRG1 dimer or unique assembly order."
    )


uri, pdrg, uxt, partial = states = tuple(cell.stock(cytosol, name, U) for name in (
    "paq_ready_uri1", "available_pdrg1", "available_uxt", "paq_uri1_pdrg1_allotment",
))
parts: tuple[Component, ...] = (
    UriSubunitLoading(subunit=pdrg, partners=uri, complete=partial).named("pdrg1_allocation"),
    UriSubunitLoading(subunit=uxt, partners=partial, complete=remaining).named("uxt_allocation"),
    *(part for label, stock in (("uri1", uri), ("pdrg1", pdrg), ("uxt", uxt)) for part in (
        Access(pool=stock).named("paq_access_" + label),
        synthesis(stock, 0 * U/T, source="Optional assembly-ready pulse."),
        degradation(stock, 0.1/T, source="Assume free ASDURF 10 T mean lifetime for free partners."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# UXT (UniProt Q9UBK9) supplies the cytosol pool read by UriSubunitLoading.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "UXT", uxt, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
