"""Q16878 RHEA:20441 and PMID 17135237. Human cysteine
dioxygenase uses one O2 per L-cysteine to yield cysteine
sulfinate. Retain ferrous iron and the mature Cys-Tyr cofactor
in active CDO1. Buffer protons. Use reported 3.1 mM cysteine
Km as an apparent midpoint with an illustrative local conversion
of 1 mM per U. No claim that this is the cellular concentration.

At equal CTH input vary CDO1 supply and compare cysteinyl-tRNA,
glutathione and hypotaurine. Each reaction moves one sulfur
equivalent from cytosolic cysteine into the existing CSAD pool.
Include the separate oxygen debit of FMO1 for taurine formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_csad import substrate, oxygen
from runs.contributions.l06_cth import cysteine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CysteineOxidation(Component):
    source = (
        "Assume separable donor and oxygen saturation with 1 U "
        "oxygen half response and 2/T maximal turnover to match "
        "the CSAD 1/T scale at unit oxygen and saturating cysteine."
    )
    enzyme: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    sulfinate: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    oxidize = cycle(rate=turnover * enzyme * thiol / (3.1 * U + thiol) * oxidant / (1 * U + oxidant),
                    per_cycle=[move(1, thiol, sulfinate), spend(1, oxidant)], publish_extent=True)


active = cell.stock(cytosol, "active_ferrous_cdo1", U)
parts: tuple[Component, ...] = (
    CysteineOxidation(enzyme=active, thiol=cysteine, oxidant=oxygen, sulfinate=substrate),
    synthesis(active, 0 * U / T, source="Optional mature enzyme supply."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime over short input pulse."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
