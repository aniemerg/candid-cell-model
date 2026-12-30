"""Couple ER reglucosylation to the shared cytosolic UDP-glucose budget.

Q9NYU1 723916/18 (IEA), 723929 (ISS). Human cell glycoproteomics,
doi:10.7554/eLife.63997, found a UGGT2 preference for soluble lysosomal
clients. Supply a compatible misfolded cohort with one eligible glycan
per client. Count one additional glucose, not successful folding. ER
lumen stages follow the boundary convention in l02_ost and never mix
directly with cytosolic UDP. The pulse needs a luminal UMP seed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_glycogen import udp_glucose
from runs.contributions.l02_dolichol import ump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LuminalGlucose(Component):
    source = (
        "UniProt G3V450 ENTPD5 functional annotation (automatic). Assume "
        "net 1:1 nucleotide sugar exchange via stable transport capacity "
        "of unresolved identity. UDP hydrolysis recycles UMP with water "
        "and Pi implicit. Assume 1 T steps at unit amounts and borrow "
        "l10_glycogen scale of 0.5/T at unit enzyme and client amounts."
    )
    cyt: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    ump_er: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    recycling = parameter(1 / (U * T), nonnegative=True)
    uptake = cycle(rate=exchange * cyt * ump_er,
                   per_cycle=[spend(1, cyt), spend(1, ump_er), form(1, donor), form(1, exported)])
    modify = cycle(rate=activity * enzyme * client * donor,
                   per_cycle=[spend(1, client), spend(1, donor), form(1, modified), form(1, udp)],
                   publish_extent=True)
    recycle = flow(source=udp, target=ump_er, rate=recycling * hydrolase * udp)


donor, udp, ump_er, client, modified, enzyme, hydrolase = (
    cell.stock(cytosol, "er_luminal_" + name, U)
    for name in ("udp_glucose", "udp", "ump", "uggt2_client", "uggt2_product", "uggt2", "entpd5")
)
route = LuminalGlucose(cyt=udp_glucose, exported=ump, donor=donor, udp=udp, ump_er=ump_er,
                      client=client, modified=modified, enzyme=enzyme, hydrolase=hydrolase)
# Borrow l10_glycogen synthetic 5 T lifetime. No endogenous estimates.
parts: tuple[Component, ...] = (route,) + tuple(
    part for stock in (enzyme, hydrolase)
    for part in (synthesis(stock, 0.2 * U / T, source="Balanced luminal delivery at 1 U."),
                 degradation(stock, 0.2 / T, source="Illustrative first order loss."))
)
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, hydrolase: 1 * U, donor: 0 * U, udp: 0 * U,
    ump_er: 0 * U, client: 0 * U, modified: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=udp).named("bl_l02_uggt2_udp_access"),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_entpd5 = measured_lifetime("ENTPD5", hydrolase)
parts = life_entpd5.renew(parts)
start.update(life_entpd5.start)


life_uggt2 = measured_lifetime("UGGT2", enzyme)
parts = life_uggt2.renew(parts)
start.update(life_uggt2.start)
