"""Cytosolic translation and posttranslational targeting at peroxisomes.

P40855 GO:0036105 and GO:0045046. Human PEX26 targeting (PMID
16763195) and stabilization of newly synthesized membrane proteins
(PMID 14709540) motivate protection during transit. Model one functional
carrier allocation per client without converting binding sites to molecules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr, l09_turnover as proteasome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeroxisomeDelivery(Component):
    source = (
        "Assume stable PEX19 capacity and implicit docking partners. "
        "Compare carrier binding on the 1 T translation timescale at unit "
        "carrier to slower competing proteasome capture (0.5 per U per T, "
        "borrowed from l09_erad). Tagging of unprotected PEX26 is hypothetical."
    )
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    clearance = parameter(0.5 / (U * T), nonnegative=True)
    protect = cycle(rate=binding * free * client,
                    per_cycle=[spend(1, free), spend(1, client), form(1, loaded)])
    insert = cycle(rate=transit * loaded,
                   per_cycle=[spend(1, loaded), form(1, free), form(1, delivered)])
    divert = cycle(rate=clearance * slots * client,
                   per_cycle=[spend(1, slots), spend(1, client), form(1, captured)])


free = cell.stock(cytosol, "free_pex19", U)
message, engaged, client, loaded, delivered, captured, products = (
    cell.stock(cytosol, "pex26_" + stage, U)
    for stage in ("mrna", "ribosomes", "free", "on_pex19", "peroxisomal", "proteasome", "peptides")
)
supply = tr.Translation(message=message, free=tr.free, engaged=engaged,
                        product=client).named("translate_pex26")
route = PeroxisomeDelivery(free=free, client=client, loaded=loaded, delivered=delivered,
                           slots=proteasome.free, captured=captured)
disposal = proteasome.Process(bound=captured, free=proteasome.free,
                              products=products).named("process_pex26")
parts: tuple[Component, ...] = (supply, route, disposal)
# Subunit capacity relative to 1 U shared ribosomes. No added client messages.
start: dict[Stock, Quantity] = {
    free: 0.25 * U, message: 0 * U, engaged: 0 * U, client: 0 * U,
    loaded: 0 * U, delivered: 0 * U, captured: 0 * U, products: 0 * U,
}
