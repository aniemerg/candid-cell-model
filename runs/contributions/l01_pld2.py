"""Connect inward PC flipping to the shared choline kinases.

At equal ATP8B1 and Golgi input compare phosphocholine supply and
surface phosphatidate with and without PLD2. Count one glycerolipid
and one choline per hydrolysis. Include PLD2 extent when comparing
remaining inner and outer PC against cumulative surface delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_atp8b1 import inner
from runs.contributions.l05_bdkrb2 import pa, pip2
from runs.contributions.l06_chkb import choline
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SurfaceHydrolysis(Component):
    source = (
        "O14939 RHEA:14445, PMID 9582313 human PLD2. PMC8193641 "
        "supports PI(4,5)P2 regulation. Assume rapid nonconsuming "
        "lipid activation at the plasma membrane, 1 U half-response, "
        "ARF state absorbed in active abundance, no acyl selectivity "
        "and buffered water and protons. Use 1 T characteristic PC "
        "turnover at unit enzyme and saturating activator."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    half = parameter(1 * U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * active * substrate * permissive / (half + permissive),
        per_cycle=[move(1, substrate, backbone), form(1, head)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_active_pld2", U)
route = SurfaceHydrolysis(active=active, substrate=inner, permissive=pip2, backbone=pa, head=choline)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady surface delivery of one active unit."),
    degradation(active, 0.05 / T, source="Illustrative 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
