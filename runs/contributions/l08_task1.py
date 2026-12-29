"""O14649 RHEA:29463. PDB 9MUH, mouse TASK-1 at pH 6.0,
supports inhibition through a proton-sensitive external gate.
Extrapolate the direction to human homodimers in K-selective mode.
Model a short imposed outward driving force as for TRESK.

Compare K returned to the sodium pump with MCT1-mediated proton
entry and exit. Proton binding is negligible on the shared buffer
scale. Only the intracellular and extracellular K amounts change
through this channel. No pH or voltage prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TaskOne(Component):
    source = (
        "Borrow TRESK dimerization and open permeability. Assume rapid "
        "inhibitory equilibrium at two equivalent sensors. Both must "
        "be free. Each has an illustrative 1 U proton midpoint."
    )
    chains: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _free = midpoint / (midpoint + protons)
    assemble = cycle(rate=pairing * chains * chains,
                     per_cycle=[spend(2, chains), form(1, dimer)])
    leak = flow(source=ki, target=ko, rate=permeability * dimer * _free * _free * ki,
                publish_total=True)


chains = cell.stock(cytosol, "available_kcnk3", U)
dimer = cell.stock(cytosol, "surface_task1_dimer", U)
route = TaskOne(chains=chains, dimer=dimer, protons=h_out, ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(chains, 0 * U / T, source="Optional surface-ready chain pulse."),
    degradation(dimer, 0.1 / T, source="Assume 10 T residence. Retire two chains per dimer."),
)
start: dict[Stock, Quantity] = {chains: 0 * U, dimer: 0 * U}
