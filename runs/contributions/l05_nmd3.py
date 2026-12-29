"""Explicit XPO1 passage for a fraction of the remodeled 60S cohort.

Q96D46, PMID 12773398 supports NMD3-dependent CRM1 export. PMID
32669547 supports the cytoplasmic NMD3 substrate. Resolve the same
GTPBP4 exit as DDX55's lumped route before passage. Each selected
particle leaves that route once. Borrow PHAX pore stripping, returning
one XPO1:Ran for existing hydrolysis. Only LSG1 release and DDX55
reimport recover adapter. The free NMD3 pulse has no net source.

Compare zero diversion with 1/(U^2 T) at equal starting precursor,
varying available XPO1. Follow snRNA competition and LSG1 completions.
Count loaded and arrived in NMD3 and pre-60S totals, arrived in Ran
and XPO1 totals. Basal export still has implicit pore access.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_ddx55 as ddx, l08_cby1 as pore
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Nmd3Passage(Component):
    source = __doc__
    ready: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    gtpase: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    diversion = parameter(0 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=diversion * ready * adapter * gtp,
                    per_cycle=[move(1, ready, loaded), spend(1, adapter), form(1, gtpase),
                               move(1, gtp, gdp), form(1, pi)], publish_extent=True)
    # P06748, PMC2593371 links mammalian NPM1 shuttling to 60S export.
    # Assume rapid exchange and a saturable throughput contribution on
    # this route. No direct NMD3 contact or fixed occupancy inferred.
    # At fixed positive diversion compare XPO1 demand with and without
    # shuttling NPM1. Assume a twofold maximum with midpoint 1 U.
    _facilitation = 1 + chaperone / (1 * U + chaperone)
    transit = cycle(rate=pore.route.transit * loaded * receptor * ran * _facilitation,
                    per_cycle=[move(1, loaded, arrived), spend(1, receptor), spend(1, ran)])
    release = cycle(rate=pore.route.stripping * ranbp2 * arrived,
                    per_cycle=[move(1, arrived, delivered), form(1, stripped)], publish_extent=True)


npm1 = cell.stock(nucleus, "shuttling_npm1", U)
loaded = cell.stock(nucleus, "nmd3_export_ready_pre60s", U)
arrived = cell.stock(cytosol, "xpo1_ran_nmd3_pre60s", U)
passage = Nmd3Passage(chaperone=npm1, ready=ddx.ready, adapter=ddx.adapter, gtpase=ddx.late.active,
                      gtp=ddx.donor.gtp, gdp=ddx.donor.gdp, pi=ddx.ions.phosphate_c,
                      loaded=loaded, receptor=pore.xpo1, ran=pore.ran_gtp, arrived=arrived,
                      ranbp2=pore.ranbp2, stripped=pore.stripped, delivered=ddx.release.particle)
parts: tuple[Component, ...] = (
    synthesis(npm1, 0 * U / T, source="Optional shuttling fraction of NPM1."),
    degradation(npm1, 0.1 / T, source="Borrow DDX55 lifetime without converting hepatocyte hours."),
    passage, Access(pool=ddx.ready).named("ddx55_ready_access"),
    Access(pool=ddx.adapter).named("nmd3_access"),
)
start: dict[Stock, Quantity] = {npm1: 0 * U, loaded: 0 * U, arrived: 0 * U}
