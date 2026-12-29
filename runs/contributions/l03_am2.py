"""CPX-3148 Identifiers and Complex properties (inferred by paralogy).
PDB 6UUS resolves the active human AM2 receptor bound to adrenomedullin
and G protein. Track one processed RAMP3 per CALCRL and one ligand site.
Ignore larger oligomers. Closed precursor and extracellular ligand pulses.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat, l12_adrb2 as gs
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdrenomedullinResponse(Component):
    source = (
        "CPX-3148 GO:0007189. Assume unit-pool association in 1 T and "
        "mean ligand residence 2 T. Borrow ADRB2 exchange scale. Existing "
        "ADRB1 allocates Gs and ADRB2 recycles it after GTP hydrolysis."
    )
    receptor: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    beta_gamma: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    pair = cycle(rate=assembly * receptor * modifier,
                 per_cycle=[spend(1, receptor), spend(1, modifier), form(1, assembled)])
    bind = cycle(rate=binding * site * ligand,
                 per_cycle=[spend(1, site), spend(1, ligand), form(1, occupied)])
    unbind = cycle(rate=dissociation * occupied,
                   per_cycle=[spend(1, occupied), form(1, site), form(1, ligand)])
    signal = cycle(rate=activation * occupied * trimer * donor,
                   per_cycle=[move(1, trimer, active), form(1, beta_gamma), move(1, donor, released)],
                   publish_extent=True)


calcrl = cell.stock(cytosol, "er_calcrl", U)
ramp3 = cell.stock(cytosol, "er_ramp3", U)
ligand = cell.stock(cytosol, "adrenomedullin_outside", U)
assembled, loaded, outbound, golgi, site, occupied = (
    cell.stock(cytosol, "am2_" + state, U)
    for state in ("er", "loaded", "outbound", "golgi", "surface", "occupied")
)
response = AdrenomedullinResponse(receptor=calcrl, modifier=ramp3, assembled=assembled,
                                  site=site, ligand=ligand, occupied=occupied, trimer=gs.trimer,
                                  active=gs.active, beta_gamma=partner, donor=gtp, released=gdp)
export = coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("am2_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=site).named("am2_delivery")
parts: tuple[Component, ...] = (response, export, delivery)
# Vary RAMP3 at fixed receptor, ligand and Gs pulses. No added cohort by default.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (calcrl, ramp3, ligand, assembled, loaded, outbound, golgi, site, occupied)
}
