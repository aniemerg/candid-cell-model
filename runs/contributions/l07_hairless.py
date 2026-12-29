"""Conditional hairless activity on shared H3K9me2 and me1.

PMID 24334705 reports activity on both marks in vitro and H3K9
demethylation in human cells. Restrict to an explicitly supplied active
nuclear cohort. As me2 becomes me1, the existing G9a probe loses relative
recruitment while GLP favors the intermediate. Subsequent loss frees
one site for SAGA. No specific gene or tissue outcome is assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l02_selenbp1 import carbon as released
from runs.contributions.l07_kdm3b import Jmjd1b, k9_free, me1, me2, oxygen
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Hairless(Jmjd1b):
    source = (
        "O43593 RHEA:60188. Borrow KDM3B's 0.5/T turnover and 1 U "
        "half-scales. Assume released me1, rapid formaldehyde exchange "
        "and buffered iron. Two oxidative cycles for complete me2 loss."
    )


active = cell.stock(nucleus, "active_hairless", U)
parts: tuple[Component, ...] = (
    Hairless(enzyme=active, di=me2, mono=me1, free=k9_free, oxygen=oxygen,
             keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, released=released),
    synthesis(active, 0 * U / T, source="Optional HR pulse with no ongoing delivery."),
    degradation(active, 0.25 / T, source="Borrow KDM3B illustrative 4 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
