"""Optional LHPP contribution to phosphate return in a liver-like cell.

Q9H008 RHEA:24576, PMID 12801912 human LHPP characterization and
tissue expression. Isolate the in vitro PPi activity. Its contribution
in cells relative to PPA1 is unknown. Do not borrow the erythrocyte
Km for LHPP or assign protein substrates. Sum PPA1 and LHPP extents
when tracking release of two Pi per PPi for GAPDH.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LhppHydrolysis(Component):
    source = (
        "Assume 1 U saturation midpoint for accessible PPi and 1/T "
        "turnover as in PPA1. Water, Mg and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * substrate / (1 * U + substrate),
                      per_cycle=[spend(1, substrate), form(2, product)], publish_extent=True)


active = cell.stock(cytosol, "active_lhpp", U)
# LHPP forms a 2-chain enzyme. Mature LHPP counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
lhpp_assembly = homomer(
    "LHPP", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9H008 (LHPP), RHEA:24576. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    LhppHydrolysis(enzyme=active, substrate=ppi, product=phosphate_c),
    Access(pool=ppi).named("cytosolic_ppi_access"),
    synthesis(lhpp_assembly.chain, 0 * U / T, source="Conditional LHPP pulse."),
    degradation(active, 0.1 / T, source="Borrow PPA1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *lhpp_assembly.parts)
start.update(lhpp_assembly.start)
