"""A finite surface PI(4,5)P2 cohort links receptor occupancy to ATP demand.

P30411 GO:0004947 row 233653 (IDA) and GO:0004435 row 233649 (TAS).
PMID 18182240, cells expressing human B2 receptor, supports Gq/11 and
PLC coupling. Attribute catalytic cleavage to a separate PLC-beta pool.
The supplied receptor cohort starts occupied. Treat G-protein activation
and its nucleotide cycle as implicit in effective coupling. No ligand
dose, receptor specificity of individual PLC isoforms or calcium transient
is inferred. Track surface 1,2-DAG independently of Golgi or droplet DAG.

Compare occupied receptor inputs at the same PI(4,5)P2 supply. For a
pulse without downstream inositol turnover the IP3 total counts every
cleavage. Count DAG and phosphatidate together for the lipid backbone
and follow the shared ATP budget during DAG phosphorylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfacePhospholipase(Component):
    source = (
        "P30411 receptor coupling. Assume effective occupancy declines "
        "over 2 T. At unit receptor input half the available PLC engages, "
        "with unit enzyme converting half the substrate per T. Water implicit."
    )
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    reset = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    uncouple = flow(source=occupied, target=inactive, rate=reset * occupied)
    cleave = cycle(
        rate=activity * enzyme * substrate * occupied / (occupied + 1 * U),
        per_cycle=[spend(1, substrate), form(1, dag), form(1, ip3)],
        publish_extent=True,
    )


class DagPhosphorylation(Component):
    source = (
        "UniProt P23743 DGKA catalytic activity. Assume permissive Ca "
        "and membrane recruitment rolled into active abundance. One ATP "
        "per DAG with illustrative 1/T use at unit enzyme and ATP."
    )
    enzyme: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * dag * atp,
        per_cycle=[spend(1, dag), spend(1, atp), form(1, pa), form(1, adp)],
        publish_extent=True,
    )


pip2 = cell.stock(cytosol, "surface_pi45p2", U)
occupied, inactive, plc, dgka, dag, pa, ip3 = (
    cell.stock(cytosol, name, U) for name in (
        "occupied_bdkrb2", "uncoupled_bdkrb2", "surface_plc_beta", "surface_active_dgka",
        "surface_12_dag", "surface_phosphatidate", "inositol_145_trisphosphate",
    )
)
response = SurfacePhospholipase(
    occupied=occupied, inactive=inactive, enzyme=plc, substrate=pip2, dag=dag, ip3=ip3,
)
kinase = DagPhosphorylation(enzyme=dgka, dag=dag, pa=pa, atp=atp_c, adp=adp_c)
# The Ins(1,4,5)P3 declared here is spent by ITPKB in l12_itpkb, by the
# minor 6-kinase branch of l10_ipmk_five, by the ITPK1 routing of
# l10_itpk1_branch and now by nuclear entry in l08b_npc_ip3. It had no
# allocation policy, so those simultaneous draws were unbounded; its
# one policy belongs here, with the declaration.
# The surface PI(4,5)P2 declared here is spent by the PLC-beta cleavage
# above, by SESTD1 docking in l09_sestd1, by the other surface binders that
# import it, and now by apical ATP4A:ATP4B in l08b_atp4a_ppi. Those
# simultaneous draws were unbounded, so its one policy belongs here too.
parts: tuple[Component, ...] = (response, kinase,
    Access(pool=ip3).named("cytosolic_ins_145_p3_access"),
    Access(pool=pip2).named("surface_pi45p2_access"), *(
    rule for enzyme in (plc, dgka) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady delivery of active membrane enzyme."),
        degradation(enzyme, 0.1 / T, source="Synthetic 10 T mean active lifetime."),
    )
))
# No stimulated receptor cohort in the reference. Lipid amounts are arbitrary.
start: dict[Stock, Quantity] = {
    occupied: 0 * U, inactive: 0 * U, plc: 1 * U, dgka: 1 * U,
    pip2: 1 * U, dag: 0 * U, pa: 0 * U, ip3: 0 * U,
}
