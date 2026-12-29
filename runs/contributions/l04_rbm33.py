"""PMID 35589130, human NORAD export via RBM33 and TREX-NXF1.
Borrow TREX availability as a shared scaffold without requiring ALY.
PMID 26724866 reports 15 PUM response elements per RNA in HCT116.
Use as a capacity estimate, assuming independent access for PUM1
and ignoring PUM2 competition and higher-order clustering.

Compare fixed nuclear NORAD with and without RBM33 for PUM1 available
to CDKN1B. Count one RNA in each nuclear form and one cytosolic RNA
per 15 total sites. Include occupied sites in PUM1 totals. No turnover
of this stable RNA on the export timescale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_nxf1 as export, l04_pum1 as target
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NoradDelivery(Component):
    source = "Borrow 1/T unit encounters and 1 T TAP transit. Return TREX on loading."
    nuclear: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=capture * nuclear * reader * scaffold,
                    per_cycle=[move(1, nuclear, staged), spend(1, reader), spend(1, scaffold)])
    load = cycle(rate=export.loading.capture * staged * receptor,
                 per_cycle=[move(1, staged, loaded), spend(1, receptor), form(1, reader), form(1, scaffold)])
    deliver = cycle(rate=transit * loaded,
                    per_cycle=[spend(1, loaded), form(1, receptor), form(15, sites)], publish_extent=True)


nuclear, reader, staged, loaded = (
    cell.stock(nucleus, n, U) for n in ("norad", "free_rbm33", "rbm33_trex_norad", "tap_norad")
)
sites = cell.stock(cytosol, "norad_free_sites", U)
occupied = cell.stock(cytosol, "norad_pum1_sites", U)
parts: tuple[Component, ...] = (
    NoradDelivery(nuclear=nuclear, reader=reader, scaffold=export.trex.free, staged=staged,
                  receptor=export.pair, loaded=loaded, sites=sites),
    Access(pool=target.pum1).named("pum1_access"),
    CapPartner(cap=sites, partner=target.pum1, occupied=occupied,
               association=10 / (U * T), dissociation=1 / T).named("norad_pum1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nuclear, reader, staged, loaded, sites, occupied)}
