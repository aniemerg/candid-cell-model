"""Vary active PERK at fixed spent eIF2 and follow both exchange routes.
Count inhibited complexes and free phospho-eIF2 alongside spent and
ready trimers. l01_hri owns phosphate release and eIF2B sequestration.
No activation is inferred from ER cargo occupancy.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_hri import phospho
from runs.contributions.l05_exchange import spent
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PerkActivity(Component):
    source = (
        "Q9NZJ5 RHEA:17989, PMIDs 10026192 and 16418533. Count only "
        "already activated ER-resident PERK sites facing cytosol. Use "
        "one ATP per eIF2 alpha modification and the same GDP-loaded "
        "substrate restriction and unit-scale coefficient as l01_hri. "
        "Assume rapid encounter of free trimer with ER sites. Prior "
        "autophosphorylation is included in the active input boundary."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * kinase * substrate * donor,
                     per_cycle=[move(1, substrate, product), move(1, donor, released)],
                     publish_extent=True)


active = cell.stock(cytosol, "er_active_eif2ak3", U)
kinase = PerkActivity(kinase=active, substrate=spent, product=phospho, donor=atp_c, released=adp_c)
supply = synthesis(active, 0 * U / T, source="No active PERK input unless supplied.")
loss = degradation(active, 0.1 / T, source="Assume active kinase lifetime 10 T.")
parts: tuple[Component, ...] = (kinase, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
