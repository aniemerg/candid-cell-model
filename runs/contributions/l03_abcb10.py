"""Q9NRK6 RHEA:82359, PMIDs 34011630 and 37041204.

Follow finite biliverdin IX-alpha exported by inner membrane ABCB10.
Assume fast outer membrane exit to the existing BLVRA pool. Each
tetrapyrrole remains in matrix biliverdin, cytosolic biliverdin or
bilirubin. Export spends matrix ATP. Reduction uses cytosolic NADPH.
No mitochondrial heme oxidation source inferred.

Q9NRK6, PMID 37041204.
Read only the inner mitochondrial membrane cholesterol delivered
by STAR. Assume it is accessible to ABCB10 within this membrane.
An ATPase stimulation assay motivates the direction. Assume a
1 U midpoint and 2-fold limiting ATPase response. Transfer
the full increase to biliverdin export, giving 2-fold coupled
turnover. Retain ATP and biliverdin dependence and one ATP spent
per export. No independent ATPase activity or sterol transport is
implied. Membrane mole fraction and coupling remain uncertain.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""

from runs.contributions.l03_star import inside as feedback_sterol
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_blvra import biliverdin
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BiliverdinExport(Component):
    source = (
        "Q9NRK6, PMID 37041204. Assume rapid regulatory occupancy. "
        "PMID 23716676 ATPase Km 0.30 mM after liposome reconstitution "
        "versus 0.18 mM without. Use 0.30 U at assumed 1 mM ATP/U as "
        "a membrane proxy, not a biliverdin binding constant. Choose "
        "1 U cargo midpoint and 1/T turnover per dimer like ABCB7. "
        "Adopt the curated one ATP per export with buffered water and H+."
    )
    dimer: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    signal_half = parameter(1 * U, within=(0.0001, 1000))
    maximum_gain = parameter(2, within=(1, 100))
    _signal = sterol / signal_half
    _weight = _signal
    _response = (1 + maximum_gain * _weight) / (1 + _weight)
    turnover = parameter(1 / T, nonnegative=True)
    export = cycle(
        rate=turnover * _response * dimer * inside / (1 * U + inside) * atp / (0.30 * U + atp),
        per_cycle=[spend(1, inside), spend(1, atp), form(1, outside), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_abcb10_dimer", U)
inside = cell.stock(matrix, "biliverdin_ix_alpha", U)
route = BiliverdinExport(
    sterol=feedback_sterol,
    dimer=active,
    inside=inside,
    outside=biliverdin,
    atp=atp_m,
    adp=adp_m,
    pi=phosphate,
)
# ABCB10 forms a 2-chain enzyme. Mature ABCB10 counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
abcb10_assembly = homomer(
    "ABCB10", matrix, active, ((1, 1, 2),),
    particles=True, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9NRK6 (ABCB10), RHEA:82359, PMID 23716676, 30765471. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(abcb10_assembly.chain, 2 * (0.05 * U / T), source="Assume steady insertion and assembly at 1 U."),
    degradation(active, 0.05 / T, source="Borrow ABCB7 lifetime of 20 T without mapping hours."),
)
start: dict[Stock, Quantity] = {active: 1 * U, inside: 0 * U}
parts = (*parts, *abcb10_assembly.parts)
start.update(abcb10_assembly.start)
