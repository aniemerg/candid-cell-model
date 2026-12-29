"""Q8TAS1, RHEA:17989. PMID 12093740, nuclear hKIS in
mitogen-responsive cells. Assume export with CRM1 and RanGTP
as in the p27 shuttling model of Connor et al., Mol Biol Cell
14:201–213 (2003). Restrict to the early export window. Exclude
later cytosolic turnover. Distinguish Ser10 from Thr187 SKP2 clients.

At equal PUM1 and p27 translation, follow free cyclin E-CDK2 and
competing PHAX export. Add marked, arrived and released to p27
totals. Arrived holds one XPO1 and one RanGTP until stripping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_cby1 as pore
from runs.contributions.l05_cdkn1b import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class P27Export(Component):
    source = (
        "Assume 1/T modification at unit ATP and kinase, comparable "
        "to CDK2 substrate turnover. Approximate prompt commitment "
        "to export after phosphorylation. Borrow CBY1 transit and "
        "RanBP2 stripping scales. Reuse downstream RanGAP and return."
    )
    kinase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    stripping = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * available * atp,
                 per_cycle=[move(1, available, marked), move(1, atp, adp)], publish_extent=True)
    export = cycle(rate=transit * marked * receptor * ran,
                   per_cycle=[move(1, marked, arrived), spend(1, receptor), spend(1, ran)])
    strip = cycle(rate=stripping * scaffold * arrived,
                  per_cycle=[move(1, arrived, released), form(1, stripped)], publish_extent=True)


enzyme = cell.stock(nucleus, "active_uhmk1", U)
marked = cell.stock(nucleus, "p27_ps10", U)
arrived = cell.stock(cytosol, "xpo1_ran_gtp_p27_ps10", U)
released = cell.stock(cytosol, "exported_p27_ps10", U)
route = P27Export(kinase=enzyme, available=free, marked=marked, arrived=arrived,
                  released=released, atp=atp_c, adp=adp_c, receptor=pore.xpo1,
                  ran=pore.ran_gtp, scaffold=pore.ranbp2, stripped=pore.stripped)
parts: tuple[Component, ...] = (
    route, Access(pool=free).named("free_p27_access"),
    synthesis(enzyme, 0 * U / T, source="Transient nuclear kinase pulse."),
    degradation(enzyme, 0.1 / T, source="Assume kinase persists for ten transfer times."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, marked, arrived, released)}
