"""Optional BMP-responsive surface cohort.

R03 P27037 rows 221550 and 221560. In human U2OS cells, PMID 35177083
links BMP9 responses through ACVR2A/B and ALK2/3 to SMAD1/5/8. Isolate
a representative ACVR2A-ALK2 branch with permissive ligand. No exclusive
receptor specificity is implied. Track one effective activation phosphate
on ALK2 and two C-terminal phosphates per activated SMAD1, leaving extra
receptor sites and reversal unresolved during this finite pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_smad import smad1_p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BMPTransfer(Component):
    source = (
        "Approximate the two kinase stages by net phosphorylation. "
        "At unit ATP and enzyme assume one ALK2 activation per T, "
        "with half the completion rate for the two-transfer SMAD step. "
        "Linear ATP dependence pools successive transfers."
    )
    type_ii: Stock = reads_amount(U)
    type_i: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    writing = parameter(0.5 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=activation * type_ii * type_i * atp,
        per_cycle=[spend(1, type_i), spend(1, atp), form(1, activated), form(1, adp)],
        publish_extent=True,
    )
    transmit = cycle(
        rate=writing * activated * substrate * atp,
        per_cycle=[spend(1, substrate), spend(2, atp), form(1, product), form(2, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_acvr2a_bmp9", U)
alk2 = cell.stock(cytosol, "available_alk2", U)
activated = cell.stock(cytosol, "active_alk2", U)
smad1 = cell.stock(cytosol, "unphosphorylated_smad1", U)
route = BMPTransfer(type_ii=active, type_i=alk2, activated=activated,
                    substrate=smad1, product=smad1_p, atp=atp_c, adp=adp_c)
supply = synthesis(active, 0 * U / T, source="No continued delivery after an ACVR2A pulse.")
loss = degradation(active, 0.1 / T, source="Assume 10 T active surface lifetime.")
parts: tuple[Component, ...] = (
    route, supply, loss,
    # BMP9 here, BMP6 and BMP7 recruitment and FKBP12 shielding (l01b_acvr1_fkbp1a) draw on free ALK2.
    Access(pool=alk2).named("available_alk2_access"),
)
# Supply an occupied ACVR2A pulse and follow SMAD4-bound CREBBP.
# Keep total ALK2 fixed. One SMAD1 unit matches the 0.5 U SMAD4 pool.
start: dict[Stock, Quantity] = {active: 0 * U, alk2: 1 * U, activated: 0 * U, smad1: 1 * U}
