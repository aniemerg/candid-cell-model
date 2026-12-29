"""Q9UK58. PMID 38059508 supports both cyclins L1 and L2 as
partners of the human CDK11 complex. Resolve L1 as a competing input
to the same active kinase pool. Match assembly and turnover parameters
to L2 in the absence of relative kinetic information. Compare a fixed
L2 pulse with and without L1 for L2 incorporation and SF3B1 marking.
Sum both assembly extents to obtain kinase and SAP30BP commitments.
The preassembled baseline remains separate from free partner inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_ccnl2 as partner
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


cyclin = cell.stock(nucleus, "free_ccnl1", U)
parts: tuple[Component, ...] = (
    partner.Access(pool=cyclin).named("ccnl1_assembly_access"),
    synthesis(cyclin, 0 * U / T, source="Optional nuclear cyclin L1 pulse."),
    degradation(cyclin, 0.1 / T, source="Borrow L2 free lifetime of 10 T."),
    partner.CyclinLAssembly(cyclin=cyclin, kinase=partner.kinase, activator=partner.activator,
                            complexed=partner.active).named("cyclin_l1_assembly"),
)
start: dict[Stock, Quantity] = {cyclin: 0 * U}
