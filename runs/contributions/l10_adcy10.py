"""MAR04000. Optional cytosolic ADCY10. Compare PDE1B and PKA
access at matched receptor activity as carbonic anhydrase hydrates
CO2. Bicarbonate acts as a signal, with no net carbon consumption.
Each ATP contributes its adenylate to cAMP and releases one PPi.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_pde1b import camp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleCyclase(Component):
    source = (
        "PMID 12609998 recombinant truncated human soluble cyclase, "
        "bicarbonate EC50 ~11 mM and up to 30-fold stimulation at "
        "10 mM ATP. Assume separable activation at 1 mM/U, MgATP "
        "half-response 10 mM with low calcium and maximal 1/T "
        "turnover. No calcium sensitization or compartment gradients."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    messenger: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(11 * U, within=(0.001, 1000))
    _fraction = (half / 30 + signal) / (half + signal)
    cyclize = cycle(rate=turnover * enzyme * _fraction * substrate / (10 * U + substrate),
                    per_cycle=[move(1, substrate, messenger), form(1, released)], publish_extent=True)


active = cell.stock(cytosol, "soluble_active_adcy10", U)
reaction = SolubleCyclase(enzyme=active, signal=bicarbonate, substrate=atp_c, messenger=camp, released=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional active pulse without replenishment."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, }
