"""PNPLA2 releases one acyl chain per supplied triacylglycerol.

Q96AD5 GO:0004806 and PMID 17603008 support stopping the first
hydrolysis at 1,3-diacylglycerol. Choose a pulse with palmitate at
sn-2, without generalizing to all droplets. Human ACSL1 P33121 reaction
supplies the ATP-to-AMP stoichiometry. Cytosolic handles represent
active droplet lipase and cytosol-facing ligase. Assume sufficient water
and coactivator. At unit concentrations let activation proceed twice
as fast as lipolysis, allowing ATP and CoA limitation to emerge.
CPT1 and PIGW draw on the same resulting palmitoyl-CoA."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c


class DropletMobilization(Component):
    source = __doc__
    lipase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    palmitate: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    release = cycle(
        rate=hydrolysis * lipase * tag,
        per_cycle=[spend(1, tag), form(1, dag), form(1, palmitate)], publish_extent=True,
    )
    activate = cycle(
        rate=ligation * ligase * palmitate * coa * atp,
        per_cycle=[spend(1, palmitate), spend(1, coa), spend(1, atp),
                   form(1, acyl), form(1, amp), form(1, ppi)], publish_extent=True,
    )


lipase = cell.stock(cytosol, "droplet_active_pnpla2", U)
ligase = cell.stock(cytosol, "active_acsl1", U)
tag = cell.stock(cytosol, "droplet_sn2_palmitoyl_tag", U)
dag = cell.stock(cytosol, "droplet_13_dag", U)
palmitate = cell.stock(cytosol, "palmitate", U)
reaction = DropletMobilization(
    lipase=lipase,
    ligase=ligase,
    tag=tag,
    dag=dag,
    palmitate=palmitate,
    coa=coa,
    acyl=acyl_c,
    amp=amp,
    ppi=ppi,
    atp=atp_c,
)
# LIPE in l01_lipe and transacylation in l10_pnpla2_transacylase both draw on DAG.
parts: tuple[Component, ...] = (reaction, Access(pool=dag).named("droplet_13_dag_access"), *(
    process for enzyme in (lipase, ligase,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    lipase: 1 * U,
    ligase: 1 * U,
    tag: 0 * U,
    dag: 0 * U,
    palmitate: 0 * U,
}
