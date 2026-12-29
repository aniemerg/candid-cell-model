"""Q96RN1 RHEA:75295. PMID 11834742 reports tissue-restricted
expression and oocyte anion transport. Use only the annotated
one sulfate for one chloride mode as an optional gonadal cell
comparison. Omit oxalate transport and interactions with CFTR.

At fixed external sulfate vary chloride partition. Compare PAPSS1
substrate use and Na-coupled sulfate demand. One net inward sulfate
costs one outward chloride and adds one net negative charge inside.
Assume zero voltage maintained externally.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_slc13a1 import inside, outside
from runs.contributions.l12_slc26a3 import ChlorideExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfateChloride(ChlorideExchange):
    source = (
        "Borrow DRA symmetric competition with 1/T maximum turnover "
        "and 1 U apparent affinity scales at equal volumes. Here bi "
        "and bo denote sulfate, so secrete moves chloride out while "
        "importing sulfate. No measured affinities assumed."
    )


active = cell.stock(cytosol, "surface_slc26a8", U)
route = SulfateChloride(carrier=active, bi=inside, bo=outside, ci=chloride_in, co=chloride_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional surface cohort."),
    degradation(active, 0.05 / T, source="Borrow SLC26A2 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
