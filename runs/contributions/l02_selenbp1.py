"""Q13228 397431-2 and 397438 (IEA). Cytosolic methanethiol accounting.

Redox Biology S2213231723002082 supports active copper-loaded enzyme
in recombinant assays. Include bound metal in active capacity. No
selenium consumption or direct NAD(P)H debit. Redox demand can pass
through l05_catalase peroxide handling to reduced thioredoxin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ThiolOxidation(Component):
    source = (
        "GO:0018549. Buffer water and protons. Synthetic 1/T turnover "
        "per substrate at unit enzyme and oxygen, with proportional access "
        "up to twice that oxygen demand. Track carbon and sulfur separately."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(oxygen, capacity=limit * oxygen, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(rate=activity * active * substrate * oxygen,
                    per_cycle=[spend(1, substrate), spend(1, oxygen), form(1, peroxide),
                               form(1, sulfur), form(1, carbon)], publish_extent=True)


active, substrate, sulfur, carbon = (
    cell.stock(cytosol, name, U) for name in
    ("active_selenbp1", "methanethiol", "sulfide", "formaldehyde")
)
route = ThiolOxidation(active=active, substrate=substrate, oxygen=oxygen, peroxide=cytosolic,
                       sulfur=sulfur, carbon=carbon)
supply = synthesis(active, 0.1 * U / T, source="Assumed steady metal-loaded delivery at 1 U.")
loss = degradation(active, 0.1 / T, source="Assume 10 T active lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, sulfur: 0 * U, carbon: 0 * U}
