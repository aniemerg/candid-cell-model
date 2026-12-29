"""ZNF217 competes with ZEB1 for CtBP1 and with JADE2 for CoREST.

R-HSA-9768071. PMID 17130829, human co-purification, promoter
occupancy and enzyme assays, support CtBP1 and CoREST/HDAC2/LSD1
on a ZNF217 complex. Capture one of each on a competent CDH1 promoter.
Treat recruitment as concerted, without inferring assembly order.
Exclude other footprints during occupancy, so fewer CDH1 transcripts
can enter existing export.

Keep K4 oxidation through the same accessible cohort. Restrict HDAC2
to local targets outside the bulk K27 assay while held. No explicit
local K27 reaction is inferred. Release returns an intact CoREST unit
for JADE2 exchange and restores free CtBP1. No second KDM1A supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_lsd1 as lsd
from runs.contributions.l04_zeb2 import vacant
from runs.contributions.l07_ctbp import ctbp1
from runs.nuclear_inventory import cell, nucleus


class Znf217Capture(Component):
    source = "PMID 17130829. Assume 1 T capture at unit partners and 2 T residence as for ZEB1."
    factor: Stock = reads_amount(U)
    ctbp: Stock = reads_amount(U)
    corest: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=k * factor * ctbp * corest * ac.recruitable.of(site, opened, closed),
                 per_cycle=[spend(1, site), spend(1, factor), spend(1, ctbp), spend(1, corest), form(1, bound)])
    release = cycle(rate=off * bound,
                    per_cycle=[spend(1, bound), form(1, site), form(1, factor), form(1, ctbp), form(1, corest)])


factor = cell.stock(nucleus, "free_znf217", U)
bound = cell.stock(nucleus, "cdh1_znf217_ctbp1_corest", U)
parts: tuple[Component, ...] = (
    Znf217Capture(factor=factor, ctbp=ctbp1, corest=lsd.corest, site=vacant, bound=bound,
                  opened=ac.opened, closed=ac.closed),
    lsd.K4Oxidation(active=bound, zero=lsd.me0, mono=lsd.me1, di=lsd.me2,
                    carbon=lsd.released, oxidant=lsd.peroxide).named("znf217_k4"),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
