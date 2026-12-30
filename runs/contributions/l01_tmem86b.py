"""Add a C16 vinyl ether lyso-PC pulse at the ER.

One GPC enters GPCPD1 and one C16 aldehyde joins the SGPL1 product per
cleavage. Include both sources for aldehyde and PNPLA6 for GPC balance.
Intact CEPT1 plasmenylcholine still carries an sn-2 chain and is excluded.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_gpat3 import lpa
from runs.contributions.l12_pnpla6 import gpc
from runs.contributions.l12_sgpl1 import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VinylEtherCleavage(Component):
    source = (
        "Q8N661 row 543371 IDA. PMID 21515882 purified rat liver enzyme, "
        "apparent Km ~50 micromolar for lysoplasmenylcholine and competitive "
        "LPA Ki ~20 micromolar. Borrow 2.5 ratio for human TMEM86B. "
        "Assume equal membrane access and 1 U substrate at half-saturation "
        "without LPA. Set maximum 2/T for unit turnover at that point. "
        "Ignore inhibitor depletion and buffer water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    activity = parameter(2 / T, nonnegative=True)
    relative = parameter(2.5, nonnegative=True)
    cleave = cycle(
        rate=activity * enzyme * substrate / (1 * U + substrate + relative * inhibitor),
        per_cycle=[spend(1, substrate), form(1, head), form(1, chain)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_tmem86b", U)
substrate = cell.stock(cytosol, "er_1_alkenyl_c16_gpc", U)
reaction = VinylEtherCleavage(enzyme=active, substrate=substrate, inhibitor=lpa, head=gpc, chain=aldehyde)
supply = synthesis(active, 0.05 * U / T, source="Assume ER insertion balancing 1 U enzyme.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T lifetime from GPCPD1.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l01_tmem86b_active_access"),
)
