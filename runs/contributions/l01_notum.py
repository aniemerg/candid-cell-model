"""Extracellular continuation of l03_porcn with the same location convention.

Compare active NOTUM supply at fixed palmitoleoyl-CoA pulse. Add stripped
to outside for total secreted WNT3A and released to esterified intermediates
for C16:1 balance. Free fatty acid cannot directly refill the CoA donor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_porcn import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class WntDeacylation(Component):
    source = (
        "Q6P988 row 490114 IDA, doi:10.1038/nature14259 human protein "
        "kinetics and mass spectrometry support Wnt ester hydrolysis. "
        "Use this direct substrate assignment over GO:0004629 TAS row "
        "490106. No generic phospholipid cleavage. Assume uniform enzyme "
        "access with localization folded into the 1/T removal hazard at "
        "unit enzyme, comparable to export. Water implicit."
    )
    enzyme: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * ligand,
                      per_cycle=[spend(1, ligand), form(1, stripped), form(1, released)],
                      publish_extent=True)


active = cell.stock(cytosol, "extracellular_active_notum", U)
stripped = cell.stock(cytosol, "extracellular_deacylated_wnt3a", U)
released = cell.stock(cytosol, "extracellular_palmitoleate", U)
reaction = WntDeacylation(enzyme=active, ligand=outside, stripped=stripped, released=released)
supply = synthesis(active, 0.05 * U / T, source="Assume secretion balances 1 U accessible NOTUM.")
loss = degradation(active, 0.05 / T, source="Borrow PORCN 20 T scale without measured stability.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, stripped: 0 * U, released: 0 * U}
