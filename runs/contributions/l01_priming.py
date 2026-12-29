"""Single priming cost for a supplied cohort, independent of repeated side binding."""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp, l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArpPriming(Component):
    source = (
        "R03 CPX-2592 GO:0005524 and Description suggest ATP dependence. "
        "Hypothesize one net ATP to ADP per newly competent complex, with "
        "phosphate implicit. Neither hydrolysis timing nor stoichiometry is "
        "established here. Assume competence persists through detachment. "
        "Preloaded free complexes have already paid this illustrative cost."
    )
    latent: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    conversion = parameter(0.6 / (U * T), nonnegative=True)
    prime = cycle(
        rate=conversion * latent * atp,
        per_cycle=[spend(1, latent), spend(1, atp), form(1, competent), form(1, adp)],
        publish_extent=True,
    )


latent = cell.stock(cytosol, "cpx2592_unprimed", U)
priming = ArpPriming(latent=latent, competent=arp.free, atp=energy.atp_c, adp=energy.adp_c)
parts: tuple[Component, ...] = (priming,)
# No extra cohort in the original scenarios. Supply explicitly for the priming comparison.
start: dict[Stock, Quantity] = {latent: 0 * U}
