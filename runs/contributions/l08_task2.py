"""O95279 RHEA:29463. PMC2878019, distinct internal and external
pH sensors in TASK-2 recordings. Assume both permissive gates are
necessary for passage. Use the basolateral renal context, under
short outward K drive. Proton amounts proxy local activities only.

Compare K return to the Na/K pump after identical lactate pulses
with differing MCT1 availability. Acid redistribution can open
one gate while suppressing the other. No protons consumed. Count
two available chains per assembled dimer and K on both sides.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_task1 import TaskOne
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TaskTwo(TaskOne):
    source = (
        "Borrow TASK1 dimerization and open permeability. Assume "
        "internal 1 U and external 0.2 U inhibitory midpoints to give "
        "low availability at unit proton inputs. No measured pH mapping."
    )
    internal: Stock = reads_amount(U)
    external_half = parameter(0.2 * U, within=(0.001, 1000))
    _outer = external_half / (external_half + TaskOne.protons)
    _inner = TaskOne.midpoint / (TaskOne.midpoint + internal)
    leak = flow(source=TaskOne.ki, target=TaskOne.ko,
                rate=TaskOne.permeability * TaskOne.dimer * _outer * _inner * TaskOne.ki,
                publish_total=True)


chains = cell.stock(cytosol, "available_kcnk5", U)
dimer = cell.stock(cytosol, "basolateral_task2_dimer", U)
route = TaskTwo(chains=chains, dimer=dimer, internal=h_in, protons=h_out,
                ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(chains, 0 * U / T, source="Optional renal chain cohort."),
    degradation(dimer, 0.1 / T, source="Borrow TASK1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {chains: 0 * U, dimer: 0 * U}
