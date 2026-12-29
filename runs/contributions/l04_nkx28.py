"""A conditional AFP-positive promoter cohort in the common Pol II pool.

O15522 GO:0000978 and GO:0001228. PMID 12167706 reports occupancy and
loss of endogenous human AFP expression with reduced Nkx2.8 but no
stimulation in transient assays. Model a permissive, pre-established
AFP context, without sufficiency in other cells. Other required factors
are implicit. Leave the optional factor absent in the generic baseline.
Uncommitted background Pol II share remains with untracked genes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class PromoterBinding(Component):
    source = "O15522. Borrow open chromatin gating and association scale from E2F occupancy."
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * free * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, free), spend(1, vacant), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, vacant)],
    )


class AFPTranscription(mnt.MNTTemplate):
    source = "PMID 12167706. Bound sites support the occupancy-dependent AFP fraction only."


nkx28 = cell.stock(nucleus, "nkx28_available", U)
vacant = cell.stock(nucleus, "afp_unoccupied", U)
bound = cell.stock(nucleus, "afp_nkx28", U)
rna = cell.stock(nucleus, "afp_induced_rna", U)
promoter = PromoterBinding(
    free=nkx28, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed,
)
output = AFPTranscription(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=bound, message=rna,
)
parts: tuple[Component, ...] = (promoter, output)
# Synthetic locus weight 0.1% of the 1 U background. Closed supplied factor.
start: dict[Stock, Quantity] = {nkx28: 0 * U, vacant: 0.001 * U, bound: 0 * U, rna: 0 * U}
