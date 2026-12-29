"""PMID 16946708, normal human myoblasts. The RNA-dependent CELF1
and hnRNP H complex contributes to maximal INSR exon 11 suppression.
Use the direction only and supply nuclear regulators separately from
cytosolic translation pools. Interpret the existing INSR pulse in a
myoblast context when both regulators are supplied. Background skipping
still occurs without this cooperative contribution.

Compare short versus long templates at equal precursor and MBNL2 with
and without nuclear HNRNPH1. Each held precursor accounts for one of
each regulator until release. Lump processing and export as in MBNL2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_mbnl2 as insr
from runs.nuclear_inventory import cell, nucleus


class MyoblastSkipping(Component):
    source = "Assume 1 T cooperative commitment at unit factors and 1 T processing, matching basal INSR timescale."
    hn: Stock = reads_amount(U)
    celf: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    commit = cycle(rate=capture * hn * celf * precursor,
                   per_cycle=[move(1, precursor, held), spend(1, hn), spend(1, celf)])
    skip = cycle(rate=processing * held,
                 per_cycle=[move(1, held, short), form(1, hn), form(1, celf)], publish_extent=True)


hn, celf, held = (cell.stock(nucleus, name, U) for name in
                  ("available_hnrnph1", "available_celf1", "insr_hnrnph1_celf1"))
parts: tuple[Component, ...] = (
    MyoblastSkipping(hn=hn, celf=celf, precursor=insr.pre, held=held, short=insr.short),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (hn, celf, held)}
