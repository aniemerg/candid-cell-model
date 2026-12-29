"""Resolve redundant NFI occupancy at HEY1.

Q14938 GO:0000122 IDA 426735. In human glioblastoma cells all four NFI
family members bind the HEY1 promoter region (PMID 30195713). Represent
one effective promoter footprint shared by NFIX and a pool of the other
three. Equal repression, exclusion and binding rates are assumptions.
Count competent factor sets. Borrow opening, dwell time and background
weight from the CDH1 promoter example. A fixed 0.25 U alternative cohort
allows basal occupancy even before optional NFIX is supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs import accessibility as ac
from runs.contributions import l04_nkx28 as sites, l04_zeb2 as z, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class NFIBinding(sites.PromoterBinding):
    source = "PMID 30195713. Reversible NFI binding gated by chromatin opening."


class HEYAccess(Component):
    source = "Assume two promoter encounters per T before open-fraction gating."
    vacant: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(vacant, capacity=ceiling * vacant, grant=proportional)


class HEYTranscription(z.CadherinTranscription):
    source = "Q14938. Remaining accessible HEY1 sites contribute to the Pol II share."


nfix = cell.stock(nucleus, "competent_nfix", U)
other = cell.stock(nucleus, "other_nfi_sets", U)
vacant = cell.stock(nucleus, "hey1_available", U)
bound = cell.stock(nucleus, "hey1_nfix", U)
alternative = cell.stock(nucleus, "hey1_other_nfi", U)
# l04_hey1_kdr exports this pool for HEY1 translation. Read the published
# transcription total, not this amount, for cumulative HEY1 output.
rna = cell.stock(nucleus, "hey1_rna", U)
parts: tuple[Component, ...] = (
    HEYAccess(vacant=vacant),
    NFIBinding(free=nfix, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed).named("hey1_x"),
    NFIBinding(free=other, vacant=vacant, bound=alternative, opened=ac.opened, closed=ac.closed).named("hey1_abc"),
    HEYTranscription(
        vacant=vacant, opened=ac.opened, closed=ac.closed, productive=ac.productive,
        actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna,
    ),
)
start: dict[Stock, Quantity] = {
    nfix: 0 * U, other: 0.25 * U, vacant: 0.001 * U, bound: 0 * U, alternative: 0 * U, rna: 0 * U,
}
