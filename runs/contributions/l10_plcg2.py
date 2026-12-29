"""Conditional PLCG2 branch at the cytosolic membrane face.

P16885 RHEA:33179. PMID 18704487 finds Rac1-dependent IP3 production
in stimulated mouse platelets despite intact PLCG2 phosphorylation.
Borrow qualitative dependence only in a primed platelet-like context.
Treat Rac1-GTP as a rapid permissive signal without net hydrolysis
or sequestration. This does not assign a Rac1 binding affinity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import dag, ip3, pip2
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RacSensitiveCleavage(Component):
    source = (
        "Assume 0.5 U Rac1 midpoint on the Armus scale and dilute PIP2 "
        "turnover as for PLCG1. Pool raft and accessible surface lipid. "
        "Hydrolysis produces paired DAG and IP3 with buffered solvent."
    )
    primed: Stock = reads_amount(U)
    rac_gtp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * primed * substrate * rac_gtp / (rac_gtp + 0.5 * U),
        per_cycle=[spend(1, substrate), form(1, lipid), form(1, soluble)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "primed_surface_plcg2", U)
parts: tuple[Component, ...] = (
    RacSensitiveCleavage(primed=active, rac_gtp=rac, substrate=pip2, lipid=dag, soluble=ip3),
    synthesis(active, 0 * U / T, source="Supply an optional preactivated cohort."),
    degradation(active, 0.1 / T, source="Assume 10 T mean primed lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
