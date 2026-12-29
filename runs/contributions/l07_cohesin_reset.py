"""Reactome R-HSA-2545203. Human HDAC8 and SMC3 recycling.

PMID 22885700 associates persisting acetyl-SMC3 with retention of
cleaved RAD21. Use one SMC1A:SMC3:STAG2 complement with both K105
and K106 acetylated per separated domain from l05_espl1. Acetyl marks
are inherited from before the mitotic scenario. Exclude unsupported
domains and intact meiotic rings. Treat postmitotic nuclear inclusion
as a supplied window and require both hydrolyses before fragments leave.
New intact RAD21 plus buffered loading machinery makes a ring available
to the next replication scenario. Neither cell-cycle timing nor loading
ATP costs are resolved here.

At equal separated input and return window, active HDAC8 increases
the ESCO2 bare substrate supply and draws on free RAD21. Count each
cleaved, double, single, recycled or reloaded ring once in STAG2 totals.
Each fully reset ring yields two acetate and one RAD21 fragment set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l04_esco2 import bare
from runs.contributions.l05_espl1 import cleaved
from runs.contributions.l07_rad21 import rad21
from runs.contributions.l09_hdac8 import active, acetate
from runs.nuclear_inventory import cell, nucleus


class CohesinReset(Component):
    source = (
        "Assume 1 T inclusion and replacement times at unit inputs. Borrow "
        "0.4/(U T) accessible-site rate from l09_hdac8 without nucleosome "
        "suppression, two equivalent sites then one, water buffered."
    )
    separated: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    window: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    replacement: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    inclusion = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    recover = flow(source=separated, target=double, rate=inclusion * window * separated)
    first = cycle(rate=2 * activity * enzyme * double,
                  per_cycle=[move(1, double, single), form(1, released)])
    last = cycle(rate=activity * enzyme * single,
                 per_cycle=[move(1, single, recycled), form(1, released), form(1, fragments)])
    close = cycle(rate=loading * recycled * replacement,
                  per_cycle=[move(1, recycled, ready), spend(1, replacement)], publish_extent=True)


window, double, single, recycled, fragments = states = tuple(cell.stock(nucleus, key, U) for key in (
    "postmitotic_cohesin_return_window", "cleaved_stag2_smc3_ac2", "cleaved_stag2_smc3_ac1",
    "recycled_smc1a_smc3_stag2", "released_rad21_fragment_sets",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    CohesinReset(separated=cleaved, double=double, single=single, window=window, enzyme=active,
                 released=acetate, recycled=recycled, fragments=fragments, replacement=rad21, ready=bare),
)
