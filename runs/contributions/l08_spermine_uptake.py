"""MAR05013. Resolve the inward arm via endocytosis, supported by
PMID 31996848 in mammalian cells. PMID 23458604 spermidine uptake
does not establish bidirectional OCT1 spermine permeability. Leave
the OCT1 spermidine and ATP13A2 pump kinetics unchanged.

At fixed external spermine compare AOC1 oxidation and intracellular
SMOX substrate as Rab7 activation varies. Sum bath, early, late and
free cytosolic spermine plus bound or metabolized equivalents. ATP
cost attaches to ATP13A2 export from late compartments only.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_aoc1_spermine import outside
from runs.contributions.l08_mcc import early, gtp
from runs.contributions.l09_atp13a2 import lumen
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpermineSorting(Component):
    source = (
        "Assume fluid phase capture at the l11_atp13a3 scale and uniform "
        "cargo loading. Borrow l08_mcc maturation hazard per Rab7-GTP, "
        "with rapid delivery to the ATP13A2-accessible late compartment."
    )
    bath: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    rab7: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    progression = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=bath, target=cargo, rate=uptake * patch * bath, publish_total=True)
    deliver = flow(source=cargo, target=late, rate=progression * rab7 * cargo, publish_total=True)


cargo = cell.stock(cytosol, "early_endosomal_spermine", U)
parts: tuple[Component, ...] = (
    SpermineSorting(bath=outside, patch=early, cargo=cargo, rab7=gtp, late=lumen),
    Access(pool=outside).named("external_spermine_access"),
)
start: dict[Stock, Quantity] = {cargo: 0 * U}
