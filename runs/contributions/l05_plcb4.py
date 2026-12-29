"""Q15147 RHEA:33179. Mouse cerebellar evidence PMC28111 supports
a mGluR1/Gq/PLC-beta4 branch. In a compatible neuronal cell use
GRM1's GNA11-GTP as a Gq-family proxy. Assume rapid activation with
1 U midpoint and permissive calcium. Supply additional membrane beta4
separately from the existing generic beta cohort. Borrow BDKRB2
1/T cleavage at unit fully activated enzyme. Buffer water and pH.
Vary external glutamate with GRM1 and resting G protein present.
DGKA and ITPKB see one DAG and one IP3 per lost PIP2."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l11_rgs3 import active as gtp_bound
from runs.contributions.l05_bdkrb2 import pip2, dag, ip3


class NeuronalPLC(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    pip2: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(
        rate=activity * active * switch / (half + switch) * pip2,
        per_cycle=[spend(1, pip2), form(1, dag), form(1, ip3)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_competent_plcb4", U)
reaction = NeuronalPLC(
    active=active,
    switch=gtp_bound,
    pip2=pip2,
    dag=dag,
    ip3=ip3,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
