"""ATP-dependent putrescine entry shares substrate with SLC45A4.

Compare AMD1 substrate activation and spermidine accumulation at fixed
putrescine supply. Include downstream spermine in the diamine backbone
balance. One ATP is debited only on this uptake route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_putrescine import outside, inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PoweredPolyamineEntry(Component):
    source = (
        "Q4VNC1 RHEA:29995 PMID 37371498. PMC13660768 human "
        "plasma membrane transport study motivates a surface cohort. "
        "Select putrescine only, permissive pH and buffered water. "
        "Assume 1 U ATP half response and low putrescine saturation "
        "with 1/T entry at unit carrier and ATP as for SLC45A4. "
        "Allow two unit demands per T on the same external pool."
    )
    pump: Stock = reads_amount(U)
    external_pool: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    access = share(external_pool, capacity=limit * external_pool, grant=proportional)
    import_polyamine = cycle(rate=activity * pump * external_pool * atp / (1 * U + atp),
                             per_cycle=[move(1, external_pool, cytosolic), move(1, atp, adp), form(1, pi)],
                             publish_extent=True)


active = cell.stock(cytosol, "surface_active_atp13a4", U)
parts: tuple[Component, ...] = (
    PoweredPolyamineEntry(pump=active, external_pool=outside, cytosolic=inside, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional surface ATP13A4 pulse."),
    degradation(active, 0.1 / T, source="Borrow SLC45A4 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l11_atp13a4_active_access"),
)
