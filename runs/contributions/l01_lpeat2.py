"""One alkenyl-PE pulse competes with phosphatidylcholine remodeling.

Use Q643R3 (LPEAT2, AGPAT7), distinct from the MBOAT2 enzyme called
LPCAT4 in older literature. Include the plasmalogen product in the
l06_scd5 C18 chain balance. This ether lipid remains separate from the
diacyl PE consumed in GPI processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_scd5 import oleoyl
from runs.contributions.l01_naa80 import coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AlkenylAcylation(Component):
    source = (
        "R03 Q643R3 479740, RHEA:16245. PMID 18458083, mammalian "
        "LPEAT2 activity toward ethanolamine lysophospholipids. Select "
        "the 1-alkenyl acceptor and assume availability of ER oleoyl-CoA. "
        "Use the MBOAT2 unit-input scale for comparison without implying "
        "matched affinities. Allow both reference fluxes before scaling."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    # Oleoyl-CoA is already allocated by its owner in l06_scd5.
    transfer = cycle(
        rate=activity * enzyme * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, product), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_lpeat2", U)
lyso = cell.stock(cytosol, "er_1_alkenyl_gpe", U)
product = cell.stock(cytosol, "er_oleoyl_plasmenylethanolamine", U)
route = AlkenylAcylation(enzyme=active, donor=oleoyl, acceptor=lyso, product=product, released=coa)
supply = synthesis(active, 0.02 * U / T, source="Assume unit steady supply of active ER enzyme.")
loss = degradation(active, 0.02 / T, source="Borrow illustrative 50 T DEGS2 lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, lyso: 0 * U, product: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=lyso).named("bl_l01_lpeat2_lyso_access"),
)
