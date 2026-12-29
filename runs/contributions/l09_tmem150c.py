"""B9EJG8. Track calcium through the existing PIEZO2 pore.

Anderson et al., Cell Reports 2018 Fig 1F, mouse TMEM150C with
Piezo2 in HEK cells, reports a roughly fivefold longer inactivation
time constant (3.4–3.9 versus 16.7–20.3 ms). Transfer only the
ratio. Given conflicting sensory evidence (J Gen Physiol 2022,
doi:10.1085/jgp.202213098), make this optional and assign no
independent calcium conductance to TMEM150C.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs.contributions.l01_piezo2 import parts as piezo_parts, PiezoAdaptation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PiezoPersistence(Component):
    source = (
        "Assume rapid population averaging and half-maximal slowing "
        "at 1 U surface regulator. Interpolate time constants from "
        "one to five times baseline. Keep drive and recovery fixed."
    )
    regulator: Stock = reads_amount(U)
    adaptation: Flow = reads_flow(U / T)
    slow = control(target=adaptation,
                   replace=adaptation.baseline * (1 * U + regulator) / (1 * U + 5 * regulator))


channel, = (p for p in piezo_parts if isinstance(p, PiezoAdaptation))
active = cell.stock(cytosol, "surface_tmem150c", U)
route = PiezoPersistence(regulator=active, adaptation=channel.adapt)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional surface cohort."),
    degradation(active, 0.1 / T, source="Borrow TRPM1 10 T residence."),
)
# Compare PMCA and Na/K pump demand at matched PIEZO2 pulse. Each
# ion leaves its external pool independently. Total PIEZO2 conserved.
start: dict[Stock, Quantity] = {active: 0 * U}
