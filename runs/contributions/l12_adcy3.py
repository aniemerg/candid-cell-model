"""O60266 RHEA:15389. PMID 28154525 supports olfactory ciliary
localization in mouse. Transfer that location to a sensory cilium
scenario. Use existing exchange with bulk cAMP, keeping renal PDE4C
at its zero default. No odor stimulus or receptor gain inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pde4c import local
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SensoryCyclase(Component):
    source = (
        "Assume buffered Mg, rapid ATP supply from bulk and rapid PPi "
        "return. Supply only stimulated ADCY3. Choose 1 U bulk ATP "
        "half-scale and 1/T saturated turnover. At 0.02 U active and "
        "1 U ATP this supplies 0.01 U/T, equal to cAMP efflux from "
        "0.01 U ciliary cAMP under l01_pde4c exchange."
    )
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    synthesize = cycle(rate=turnover * enzyme * atp / (half + atp),
                       per_cycle=[move(1, atp, cyclic), form(1, released)], publish_extent=True)


active = cell.stock(cilium, "active_adcy3", U)
reaction = SensoryCyclase(enzyme=active, atp=atp_c, cyclic=local, released=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional ciliary active pulse."),
    degradation(active, 0.05 / T, source="Borrow PDE4C 20 T ciliary residence."),
)
# Count each PPi released here against one added cAMP before exchange or loss.
start: dict[Stock, Quantity] = {active: 0 * U}
