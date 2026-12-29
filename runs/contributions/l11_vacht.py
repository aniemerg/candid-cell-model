"""Conditional cholinergic vesicle filling before secretion.

Seed carrier, lumenal acid and pump with the CHT1/ChAT pulse. Compare
synaptic V-ATPase recovery with uptake disabled, omitting VGLUT1 input
for a purely cholinergic pulse. Cytosolic plus lumenal acetylcholine
increases by ChAT output. Each loading displaces two available protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_cht1 import acetylcholine
from runs.contributions.l08_vglut1 import vesicle, acid, displaced
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VesicularCholineEster(Component):
    source = (
        "Q16572 RHEA:72891. Human VAChT assays report acetylcholine Km "
        "0.97 mM (PMID 8910293) and 0.75 mM (PC12 system, PMID 20225888). "
        "Assume 1 mM per cytosolic U, selecting the latter midpoint. "
        "Use 1/T turnover at saturating acetylcholine and unit acid "
        "with permissive voltage. Fold proton binding into linear acid "
        "dependence. Allow two proton units per T per unit acid and "
        "reuse the synaptic V-ATPase for recovery."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(acid, capacity=ceiling * acid, grant=proportional)
    load = cycle(rate=activity * carrier * acid * cyt / (cyt + 0.75 * U),
                 per_cycle=[move(1, cyt, lumen), move(2, acid, displaced)], publish_extent=True)


carrier = cell.stock(vesicle, "active_vacht", U)
loaded = cell.stock(vesicle, "acetylcholine", U)
route = VesicularCholineEster(carrier=carrier, cyt=acetylcholine, lumen=loaded, acid=acid, displaced=displaced)
supply = synthesis(carrier, 0 * U / T, source="Optional synaptic VAChT pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow 10 T mean residence from VGLUT1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U, loaded: 0 * U}
