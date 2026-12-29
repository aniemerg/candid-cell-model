"""SLC45A2 Q9UMX9. Choose melanosomal glucose and proton export
(PMID 35469906) over the annotated sucrose reaction. PMID 32966160
supports a role in neutralization during melanosome maturation.
Assume one proton per glucose by analogy to RHEA:72187. A buffered
proton stock cannot determine absolute luminal pH.

Compare glucose trapping and MCT1 proton availability at equal
initial melanosome loads. Count luminal and cytosolic glucose and
protons separately with other fluxes. Assume no luminal replenishment
or local metabolism during a short outward-driven pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_bloc3 import melanosome
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l10_mct1 import h_in
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MelanosomeExport(Component):
    source = (
        "Assume independent glucose and proton occupancy at 1 U "
        "each. Borrow GLUT1 turnover ceiling 1/T. Strong lumen "
        "acidification and permissive voltage are imposed. Restrict "
        "to the initial interval before driving force dissipates."
    )
    carrier: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    export_pair = cycle(
        rate=turnover * carrier * sugar / (1 * U + sugar) * acid / (1 * U + acid),
        per_cycle=[move(1, sugar, cyt), move(1, acid, protons)], publish_extent=True,
    )


carrier = cell.stock(melanosome, "slc45a2", U)
sugar = cell.stock(melanosome, "glucose", U)
acid = cell.stock(melanosome, "exchangeable_protons", U)
route = MelanosomeExport(carrier=carrier, sugar=sugar, acid=acid, cyt=glucose, protons=h_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional mature melanosome delivery."),
    degradation(carrier, 0.1 / T, source="Assume 10 T mean residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, sugar: 0 * U, acid: 0 * U}
