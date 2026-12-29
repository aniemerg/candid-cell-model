"""Reactome R-HSA-8944240, P02461. Count association of three
ER pro-alpha1(III) chains through their propeptides separately from
helix locking. Select the hydroxylated cohort carrying a remaining
cis bond represented in l02_fkbp14. Other conformers are outside
this pulse. A 3 U chain pulse replaces 1 U preassociated input.

Follow type III occupancy of shared COPII and type I cargo delay.
Each trimer state including C-cleaved collagen counts three chains.
Exclude the released C-propeptide when counting collagen backbones.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_fkbp14 import cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProcollagenHomotrimer(Component):
    source = (
        "R-HSA-8944240. Assume effective cooperative association with "
        "no resolved dimers. Borrow the type II scale 1 U/T at 3 U "
        "assembly-ready chains, with identical-partner symmetry included."
    )
    chain: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    association = parameter((1 / 27) / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * chain * chain * chain,
                     per_cycle=[spend(3, chain), form(1, trimer)], publish_extent=True)


chain = cell.stock(cytosol, "er_col3a1_chain", U)
route = ProcollagenHomotrimer(chain=chain, trimer=cis).named("type_iii_association")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {chain: 0 * U}
