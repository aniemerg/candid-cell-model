"""R-HSA-4395227. Developing mouse retina ChIP and expression
PMID 20090754 support promoter cyclin D1 recruitment of CBP and
increased acetylation. Transfer direction only to optional competent
human sites. Borrow TAF1 one acetyl per footprint and Sp1 encounter
and escape scales. Pool nuclear cyclin import into capture with
rapid return upon release. Count promoter, cyclin and CBP during
occupancy. Assume acetylated state persists through this pulse.
Use small promoter weights (e.g. 0.001 U) from residual Pol II
output with the l07_cdh1 occupied weighting. One T each maturation
and export from transcription.Transcript. miR-449 competence is
independent of this developmental input."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import flow, share, proportional
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import transcription as tx, l04_hhex as cc
from runs.contributions.l05_mir449 import message
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_saga import acetyl_coa, coa


class CyclinFootprint(Component):
    source = __doc__
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cyclin, capacity=ceiling * cyclin, grant=proportional)
    choice = share(bound, capacity=ceiling * bound, grant=proportional)
    partition = share(assembled, capacity=ceiling * assembled, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.3 / (U * T), nonnegative=True)
    delay = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * vacant * cyclin,
                 per_cycle=[spend(1, vacant), spend(1, cyclin), form(1, bound)])
    leave = cycle(rate=escape * bound,
                  per_cycle=[spend(1, bound), form(1, vacant), form(1, cyclin)])
    recruit = cycle(rate=binding * bound * cbp,
                    per_cycle=[spend(1, bound), spend(1, cbp), form(1, assembled)])
    detach = cycle(rate=escape * assembled,
                   per_cycle=[spend(1, assembled), form(1, cbp), form(1, bound)])
    write = cycle(rate=transfer * assembled * donor,
                  per_cycle=[spend(1, assembled), spend(1, donor), form(1, spent),
                             form(1, marked), form(1, cyclin), form(1, cbp)], publish_extent=True)
    process = flow(source=precursor, target=mature, rate=delay * precursor)
    export = flow(source=mature, target=message, rate=delay * mature, publish_total=True)


vacant = cell.stock(nucleus, "notch1_vacant", U)
bound = cell.stock(nucleus, "notch1_bound", U)
assembled = cell.stock(nucleus, "notch1_assembled", U)
marked = cell.stock(nucleus, "notch1_marked", U)
precursor = cell.stock(nucleus, "notch1_precursor", U)
mature = cell.stock(nucleus, "notch1_mature", U)
reaction = CyclinFootprint(
    vacant=vacant,
    bound=bound,
    assembled=assembled,
    marked=marked,
    precursor=precursor,
    mature=mature,
    cyclin=cc.product,
    cbp=crebbp,
    donor=acetyl_coa,
    spent=coa,
    message=message,
)
parts: tuple[Component, ...] = (reaction, OccupiedCadherin(
    bound=marked, opened=ac.opened, closed=ac.closed, productive=ac.productive,
    actb=tx.actb_available, aldh2=tx.aldh2_available, rna=precursor,
).named("notch1_transcription"),)
start: dict[Stock, Quantity] = {
    vacant: 0 * U,
    bound: 0 * U,
    assembled: 0 * U,
    marked: 0 * U,
    precursor: 0 * U,
    mature: 0 * U,
}
