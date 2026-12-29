"""Endogenous long-chain aldehyde oxidation at the plasma membrane.

P43353 row 270529 (TAS) gives no cellular supply of chloroallyl aldehyde.
Choose the long-chain NAD+ reaction (row 270561) for this human cell.
PMID 23721920 found C16 conversion in vitro and plasma membrane targeting,
but little support for endogenous clearance of ER-derived aldehyde by
ALDH3B1. Keep the interfacial pulse separate from l12_sgpl1.aldehyde.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FattyAldehydeOxidation(Component):
    source = (
        "Assume competent lipidated ALDH3B1 with direct access to cytosolic "
        "NAD+ and rapid palmitate exchange into the FABP1-accessible pool. "
        "Use a low-load law with one T mean conversion time at unit enzyme "
        "and NAD+. Water and protons buffered. Exclude NADP+ in this case."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * aldehyde * oxidized,
        per_cycle=[move(1, aldehyde, acid), move(1, oxidized, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_active_aldh3b1", U)
substrate = cell.stock(cytosol, "plasma_membrane_hexadecanal", U)
oxidation = FattyAldehydeOxidation(enzyme=active, aldehyde=substrate, acid=palmitate,
                                   oxidized=nad, reduced=nadh)
supply = synthesis(active, 0.1 * U / T, source="Assume steady maturation and membrane targeting.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime as for HSD17B13.")
parts: tuple[Component, ...] = (oxidation, supply, loss)
# Add a defined substrate pulse. Each conversion contributes one NADH
# and one palmitate before downstream exchange or consumption.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U}
