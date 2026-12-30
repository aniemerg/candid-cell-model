"""R-HSA-1912401, human umbilical vein endothelial cells PMID
15684396 Figs 5–6. Fra-1 promoter occupancy and Jun antibody
shifts motivate one representative Fra-1:c-Jun pair. No unique
partner assignment. Use optional acetylated sites from l05_sirt6
in this comparison. Assume double the free competent site's
transcription weight while AP-1 holds it, with no simultaneous
RUNX1 or SIRT6 engagement. Borrow 1/T encounters at unit input
and 2 T residence. Include c-Jun unavailable to COP1 in both
AP-1 pools. Follow shared precursor to NOTCH4 translation."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import flow, external, share, proportional
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l09_cop1 import client
from runs.contributions.l05_sirt6 import marked, precursor


class EndothelialActivation(Component):
    source = __doc__
    fra: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    jun: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=ceiling * pair, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * fra * jun,
                     per_cycle=[spend(1, fra), spend(1, jun), form(1, pair)])
    split = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(1, fra), form(1, jun)])
    bind = cycle(rate=association * pair * marked,
                 per_cycle=[spend(1, pair), spend(1, marked), form(1, bound)])
    release = cycle(rate=off * bound, per_cycle=[spend(1, bound), form(1, pair), form(1, marked)])
    output = flow(source=external("implicit_nucleotides"), target=precursor,
                  rate=4 * ac.elongation.turnover * productive * ac.recruitable.of(bound, opened, closed)
                  / (actb + aldh2 + 1 * U), publish_total=True)


fra = cell.stock(nucleus, "free_fosl1", U)
pair = cell.stock(nucleus, "fosl1_jun", U)
bound = cell.stock(nucleus, "notch4_fosl1_jun", U)
reaction = EndothelialActivation(
    fra=fra,
    pair=pair,
    bound=bound,
    jun=client,
    marked=marked,
    precursor=precursor,
    productive=ac.productive,
    opened=ac.opened,
    closed=ac.closed,
    actb=tx.actb_available,
    aldh2=tx.aldh2_available,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    fra: 0 * U,
    pair: 0 * U,
    bound: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=fra).named("bl_l05_notch4_ap1_fra_access"),
)
