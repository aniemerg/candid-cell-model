"""P16519 and P61278. PMID 14614908 links PC2 to production
of somatostatin-14. Select a regulated secretory scenario with
signal-cleaved, folded prosomatostatin. Use l02_scg5-matured
PC2 in place of an extra supply. Use this cohort separately
from pancreatic glucagon production. Follow only the SST-14
cut and retain the complementary fragment without further cuts.

At fixed ER input compare SSTR2 occupancy and Gi2 exchange as
7B2 processing varies. One C-terminal cargo unit passes through
COPII, granule, enzyme complex, released and receptor-bound
states. Count bound PC2 alongside idle and inhibited forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gcg import coat, enzyme
from runs.contributions.l05_sst import sst
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SomatostatinProcessing(Component):
    source = (
        "Borrow PYY 1 T sorting and 2 T release. Assume acidic "
        "granules with permissive calcium. Match glicentin 1/T "
        "maximal PC2 turnover with 1 U effective midpoint from "
        "2/(U T) binding and 1/T escape. Water buffered."
    )
    delivered: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    secretion = parameter(0.5 / T, nonnegative=True)
    pack = flow(source=delivered, target=precursor, rate=transit * delivered)
    bind = cycle(rate=capture * sites * precursor,
                 per_cycle=[move(1, precursor, held), spend(1, sites)])
    off = cycle(rate=escape * held, per_cycle=[move(1, held, precursor), form(1, sites)])
    cut = cycle(rate=cleavage * held,
                per_cycle=[move(1, held, mature), form(1, remnant), form(1, sites)], publish_extent=True)
    release = flow(source=mature, target=outside, rate=secretion * mature, publish_total=True)


er, loaded, outbound, golgi, precursor, held, remnant, mature = states = tuple(
    cell.stock(cytosol, "prosst_" + name, U) for name in (
        "er", "copii", "outbound", "golgi", "granule", "pc2", "fragment", "mature_sst14",
    )
)
parts: tuple[Component, ...] = (
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi).named("prosst_export"),
    SomatostatinProcessing(delivered=golgi, precursor=precursor, sites=enzyme, held=held,
                           remnant=remnant, mature=mature, outside=sst),
    Access(pool=held).named("pc2_prosst_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
