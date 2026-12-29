"""R-HSA-5696960. PMID 23824326 identifies H2B-selective USP49
with RVB1 and SUG1 in human cells and in vitro. Use nuclear
USP49:RUVBL1 sets distinct from cytosolic RUVBL1/2 hexamers.
Assume a single exchangeable SUG1 (Rpt6/PSMC5) joins each set
with fast nuclear transport in both directions. Count assembled
complex in Rpt6 balance against proteasome base assembly. No
separate ATP cost inferred for isopeptide hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_eny2 import H2bRemoval, h2b, ubiquitin
from runs.contributions.l09_base19 import rpt6
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Sug1Recruitment(InhibitorBinding):
    source = "Assume 1 T capture at unit PSMC5 and 2 T residence, protecting bound sets."


class Usp49Editing(H2bRemoval):
    source = (
        "Borrow SAGA 0.2/(U T) for K120ub removal, buffered water "
        "and rapid free ubiquitin exchange. Keep both ATPases bound."
    )


pair = cell.stock(nucleus, "usp49_ruvbl1_sets", U)
active = cell.stock(nucleus, "usp49_ruvbl1_psmc5", U)
parts: tuple[Component, ...] = (
    synthesis(pair, 0 * U / T, source="Optional preassociated nuclear pulse."),
    degradation(pair, 0.05 / T, source="Match free USP22 lifetime of 20 T."),
    Access(pool=pair).named("usp49_pair_access"),
    Sug1Recruitment(inhibitor=pair, partner=rpt6, bound=active),
    Usp49Editing(enzyme=active, marked=h2b.marked, site=h2b.site, ub=ubiquitin),
)
start: dict[Stock, Quantity] = {pair: 0 * U, active: 0 * U}
