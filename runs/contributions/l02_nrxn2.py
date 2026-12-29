"""Transfer a conditional NRXN2-beta pulse to a finite contact.

R03 P58401 rows 319247 (TAS) and 319254 (IEA). PMC2896269 Fig. 2
compares beta-neurexin binding to NLG1 on transfected cells. Use one
compatible beta form with extracellular calcium buffered. Do not borrow
the reported NRXN1-beta affinity or infer a functional synapse.

As in l11_copii, cytosol indexes transport stages and the membrane face.
The apposed NLG1 site budget is an external contact boundary, without
dynamics for a second cell. Count accessible sites, leaving oligomer
geometry, endocytosis and turnover outside the 4 T delivery pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as transport
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransContact(Component):
    source = (
        "P58401 GO:0097109. One delivered receptor per opposing site. "
        "At 1 U free sites use a synthetic 1/T binding hazard, twice "
        "the borrowed Golgi dispatch rate. Assume 2 T mean residence."
    )
    receptor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * receptor * sites,
        per_cycle=[spend(1, receptor), spend(1, sites), form(1, occupied)],
    )
    release = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, receptor), form(1, sites)],
    )


er = cell.stock(cytosol, "er_nrxn2_beta", U)
loaded = cell.stock(cytosol, "copii_nrxn2_beta", U)
outbound = cell.stock(cytosol, "outbound_nrxn2_beta", U)
golgi = cell.stock(cytosol, "golgi_nrxn2_beta", U)
surface = cell.stock(cytosol, "surface_nrxn2_beta", U)
sites = cell.stock(cytosol, "apposed_nlgn1_sites", U)
occupied = cell.stock(cytosol, "nrxn2_nlgn1_contacts", U)
export = transport.Budding(cargo=er, capacity=transport.free, loaded=loaded,
                           outbound=outbound, arrived=golgi).named("export_nrxn2")
delivery = transport.SurfaceDelivery(arrived=golgi, exposed=surface).named("deliver_nrxn2")
contact = TransContact(receptor=surface, sites=sites, occupied=occupied)
# l01_nlgn1_dlg4 retains PSD-95 on the trans contact.
parts: tuple[Component, ...] = (
    export, delivery, contact,
    # l02_nlgn2_nrxn2 binds the same surface pool to NLGN2 sites.
    Access(pool=surface).named("surface_nrxn2_beta_access"),
    Access(pool=occupied).named("nrxn2_nlgn1_contact_access"),
)
# Compare equal ER pulses with or without competing COPII cargo. Surface
# plus occupied equals cumulative deliveries and sites plus occupied is fixed.
# No NRXN2 cargo by default. Opposing capacity is an illustrative input.
start: dict[Stock, Quantity] = {
    er: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U,
    surface: 0 * U, sites: 0.5 * U, occupied: 0 * U,
}
