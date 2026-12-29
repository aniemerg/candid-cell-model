"""Lulu2 promotes local ARHGEF18 exchange at apical junctions.

Q9H329, PMID 22006950 supports p114RhoGEF binding and activation
by Lulu2 in epithelial cells. Transfer to human EPB41L4B and
ARHGEF18 assuming junctional localization already permissive.
Represent the added junctional component only. Background exchange
and subsequent RhoA hydrolysis remain with existing regulators.

At matched ARHGEF18 vary accessible Lulu2 and compare DIAPH1
addition and ROCK2-dependent ezrin marking. Each complex holds one
of each partner. One free GTP replaces one membrane RhoA-bound GDP
per exchange, with no additional RhoA or nucleotide synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_arhgap18 import membrane, signal
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l12_dnmbp import TubaRecruitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuluActivation(TubaRecruitment):
    source = (
        "Use Tuba encounter 1/(U T), 2 T residence and dilute exchange "
        "1/(U² T). Assume only the complex reaches this local RhoA."
    )


free = cell.stock(cytosol, "junctional_arhgef18", U)
lulu = cell.stock(cytosol, "apical_epb41l4b", U)
active = cell.stock(cytosol, "epb41l4b_arhgef18", U)
parts: tuple[Component, ...] = (
    LuluActivation(enzyme=free, scaffold=lulu, recruited=active, inactive=membrane,
                   switched=signal, donor=gtp, displaced=gdp),
    synthesis(free, 0 * U / T, source="Optional junctional p114RhoGEF input."),
    degradation(free, 0.05 / T, source="Assume FGD1-like 20 T unbound lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, lulu: 0 * U, active: 0 * U}
