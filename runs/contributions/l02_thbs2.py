"""P35442. PMID 11113133 supports LRP-dependent clearance of
MMP2 with thrombospondin-2 in fibroblasts. Select mobile mature
MMP2 and native extracellular THBS2 trimers with permissive surface
proteoglycans. Treat association and uptake as a single commitment.
The occupied state is already internal, avoiding direct inhibition
of extracellular MMP2. No effect on proenzyme activation assigned.

At matched MMP2 supply vary trimers. Compare native collagen IV
cleavage and decorin entry. Each internalized set contains three
THBS2 chains and one MMP2, with one LRP1 until sorting. Follow
to the lysosome only, without inferring vessel-level effects.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_mmp15 import active
from runs.contributions.l11_a1m import receptor, lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class ThrombospondinClearance(Component):
    source = "Assume decorin uptake scale at unit THBS2 and rapid receptor recycling after 1 T sorting."
    protease: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    entered: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U*U*T), nonnegative=True)
    sorting = parameter(1 / T, nonnegative=True)
    enter = cycle(rate=uptake * protease * trimer * receptor,
                  per_cycle=[move(1, protease, entered), spend(1, trimer), spend(1, receptor)])
    sort = cycle(rate=sorting * entered, per_cycle=[move(1, entered, delivered), form(1, receptor)],
                 publish_extent=True)


trimer = cell.stock(cytosol, "external_thbs2_trimer", U)
entered = cell.stock(cytosol, "internal_thbs2_mmp2_lrp1", U)
delivered = cell.stock(lysosome, "thbs2_mmp2_cargo", U)
parts: tuple[Component, ...] = (
    synthesis(trimer, 0 * U/T, source="Optional input of secreted THBS2 trimers."),
    ThrombospondinClearance(protease=active, trimer=trimer, receptor=receptor,
                            entered=entered, delivered=delivered),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (trimer, entered, delivered)}
