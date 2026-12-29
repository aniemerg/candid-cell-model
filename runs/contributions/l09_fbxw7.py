"""Connect the existing cyclin E1 pulse to MYC and NOTCH1 disposal.

R03 Q969H0 IPI 595540 names P24864. PMID 18559665 human cells support
nucleoplasmic FBXW7α and a relationship to cyclin E–CDK2 activity.
Use the same SCF-FBXW7 stock as l09_b56a. The competing clients draw
on the same precharged donor packages and nuclear proteasome slots.
Only the common SCF pool limits ligase assembly in this comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_cdk2 as cdk, l09_spop as n, l09_turnover as p
from runs.contributions.l09_b56a import ligase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class CyclinLicensing(Component):
    source = (
        "PMID 18559665. Lump the final licensing autophosphorylation and "
        "complex separation. Return CDK2 immediately. Assume the released "
        "phosphocyclin does not rebind in this pulse. ATP accesses nucleus "
        "rapidly as in l04_cdk2. At 1 U ATP choose half the 0.5/T rate of "
        "ordinary dissociation to allow both recycling and commitment."
    )
    complex_pool: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    licensing = parameter(0.25 / (U * T), nonnegative=True)
    separate = cycle(
        rate=licensing * complex_pool * atp,
        per_cycle=[spend(1, complex_pool), spend(1, atp), form(1, kinase),
                   form(1, licensed), form(1, adp)],
        publish_extent=True,
    )


licensed = cell.stock(nucleus, "fbxw7_eligible_ccne1", U)
tagged = cell.stock(nucleus, "tagged_ccne1", U)
occupied = cell.stock(nucleus, "proteasome_ccne1", U)
products = cell.stock(nucleus, "ccne1_peptide_equivalents", U)
licensing = CyclinLicensing(complex_pool=cdk.active, kinase=cdk.cdk2, licensed=licensed,
                            atp=atp_c, adp=adp_c)
tagging = n.Tagging(ligase=ligase, donor=n.nuclear_donor, client=licensed, tagged=tagged).named("tag_ccne1")
delivery = Delivery(extracted=tagged, available=n.nuclear_slots, occupied=occupied).named("deliver_ccne1")
processing = p.Process(bound=occupied, free=n.nuclear_slots, products=products).named("process_ccne1")
parts: tuple[Component, ...] = (
    licensing, tagging, delivery, processing, p.Access(pool=cdk.active).named("ccne1_complex_access"),
)
# All material starts in l04_cdk2. Tagged fraction of initial cohort includes
# tagged, occupied and processed material when measuring cumulative commitment.
start: dict[Stock, Quantity] = {licensed: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U}
