"""Q96S94. Human cells, PMID 38059508: CDK11 complexes contain
cyclin L and SAP30BP. Resolve the L2-containing input to the shared
SF3B1 kinase pool. Assume effective cooperative assembly without
specifying binding order, one of each per complex, and equal activity
for L2 and the existing unresolved cyclin fraction. The existing
supply covers independently preassembled complexes. Their loss retires
all three subunits. No new phosphate transfer or active kinase sink.

Compare equal nuclear CDK11A and SAP30BP pulses with and without
cyclin L2 for U4-released SF3B1 marking. One extra active complex
accounts for one of each input until turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cdk11a import active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CyclinLAssembly(Component):
    source = "Assume unit partners assemble over 1 T, short versus intact kinase turnover."
    cyclin: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=assembly * cyclin * kinase * activator,
                 per_cycle=[spend(1, cyclin), spend(1, kinase), spend(1, activator), form(1, complexed)],
                 publish_extent=True)


cyclin = cell.stock(nucleus, "free_ccnl2", U)
kinase = cell.stock(nucleus, "free_cdk11a", U)
activator = cell.stock(nucleus, "free_sap30bp", U)
partners = (("ccnl2", cyclin), ("cdk11a", kinase), ("sap30bp", activator))
parts: tuple[Component, ...] = (
    CyclinLAssembly(cyclin=cyclin, kinase=kinase, activator=activator, complexed=active).named("cyclin_l2_assembly"),
    *(part for name, stock in partners for part in (
        Access(pool=stock).named(name + "_assembly_access"),
        synthesis(stock, 0 * U / T, source="Optional free nuclear subunit pulse."),
        degradation(stock, 0.1 / T, source="Borrow 10 T intact kinase lifetime."),
    )),
)
start: dict[Stock, Quantity] = {stock: 0 * U for _, stock in partners}
