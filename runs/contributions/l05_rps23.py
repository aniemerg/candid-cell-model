"""P62266, human processome structures PMID 34516797 and early
eukaryotic uS12 association (doi:10.1093/nar/gkag036) motivate
pre-A1 capture. Assume a finite nucleolar set pulse in place of
an equal amount of available SSU machinery. After first assembly,
sets return to ordinary use with other ribosomal proteins buffered.
Each captured RNA plus processing set waits for one RPS23.

PMC3964040 identifies hydroxylated RPS23 in ribosomes. Allow either
form from OGFOD1 to enter, with rapid import folded into capture
and no presumed kinetic advantage. Match BMS1 2/(U T) RNA capture
and 4/(U T) recruitment. Count incorporated RPS23 by extents through
processing. No protein replacement over this pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move, share, proportional
from runs.contributions.l08_ogfod1 import bare, modified
from runs.contributions.l05_processome import pre
from runs.contributions.l07_sl1 import pre_rrna


class SmallSubunitProtein(Component):
    source = __doc__
    sets: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(4 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(bare, capacity=limit * bare, grant=proportional)
    choice = share(waiting, capacity=limit * waiting, grant=proportional)
    capture = cycle(rate=association * sets * precursor,
                    per_cycle=[move(1, sets, waiting), spend(1, precursor)])
    load_plain = cycle(rate=loading * waiting * bare,
                       per_cycle=[move(1, waiting, pre), spend(1, bare)], publish_extent=True)
    load_hydroxy = cycle(rate=loading * waiting * modified,
                         per_cycle=[move(1, waiting, pre), spend(1, modified)], publish_extent=True)


sets = cell.stock(nucleus, "ssu_sets_requiring_rps23", U)
waiting = cell.stock(nucleus, "ssu_waiting_rps23", U)
reaction = SmallSubunitProtein(
    sets=sets,
    waiting=waiting,
    bare=bare,
    modified=modified,
    pre=pre,
    precursor=pre_rrna,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    sets: 0 * U,
    waiting: 0 * U,
}
