"""Resolve capture before sugar addition on procollagen X.

R-HSA-8948228, PMIDs 19075007 and 20470363. COLGALT1 and COLGALT2
are alternatives. Select a site destined for both transfers, based
on porcine growth plate collagen X (Matrix Biology 1999, PII
S0945053X99000153). A trimer equivalent carries one tracked Hyl.
Follow this subset to completion rather than imposing glycosylation
on all chains entering the independent folded COL10A1 pool.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_col10a1 import folded
from runs.contributions.l02_colgalt1 import active as first
from runs.contributions.l02_colgalt2 import active as second
from runs.contributions.l02_plod3 import active as lh3
from runs.contributions.l02_uggt2 import donor as glucose, udp
from runs.contributions.l05_ugt8 import donor as galactose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenCapture(Component):
    source = (
        "Use free enzyme as in ER type IV transfer. Assume encounter "
        "before productive donor use and 2 T dissociation lifetime. "
        "Apply COLGALT1 and COLGALT2 apparent UDP-Gal midpoints of "
        "18.7 and 33.5 micromolar at 20 micromolar/U as effective "
        "transfer responses, not binding constants. Allocate free "
        "enzyme for binding and turnover. Metals and protons buffered."
    )
    free: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    half = parameter((18.7 / 20) * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    free_access = share(free, capacity=limit * free, grant=proportional)
    held_access = share(held, capacity=limit * held, grant=proportional)
    bind = cycle(rate=capture * free * site,
                 per_cycle=[move(1, site, held), spend(1, free)])
    detach = cycle(rate=release * held, per_cycle=[move(1, held, site), form(1, free)])
    add = cycle(rate=transfer * held * donor / (half + donor),
                per_cycle=[move(1, held, product), form(1, free), move(1, donor, udp)],
                publish_extent=True)


class TypeXCompletion(Component):
    source = (
        "Borrow l02_colgalt1 LH3 last glucose transfer, allowing "
        "both unit demands for the earlier Hyl site. Lump remaining "
        "folding into completion for the doubly modified cohort."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    complete = cycle(rate=activity * enzyme * donor * intermediate,
                     per_cycle=[move(1, intermediate, product), move(1, donor, udp)],
                     publish_extent=True)


site, bound1, bound2, intermediate = (
    cell.stock(cytosol, "er_col10a1_" + label, U)
    for label in ("hyl", "hyl_colgalt1", "hyl_colgalt2", "gal_hyl")
)
shared = dict(site=site, donor=galactose, udp=udp, product=intermediate)
parts: tuple[Component, ...] = (
    CollagenCapture(free=first, held=bound1, **shared).named("col10a1_colgalt1"),
    CollagenCapture(free=second, held=bound2, half=(33.5 / 20) * U, **shared).named("col10a1_colgalt2"),
    TypeXCompletion(enzyme=lh3, site=site, intermediate=intermediate, product=folded,
                    donor=glucose, udp=udp),
)
# At fixed type X Hyl vary coexpressed COLGALT2 and compare free
# COLGALT1 for type IV and X arrival in cartilage. Include each held
# state in both enzyme and trimer totals. Two UDP per completion from Hyl.
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound1, bound2, intermediate)}
