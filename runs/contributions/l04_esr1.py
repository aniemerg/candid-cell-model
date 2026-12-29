"""Resolve repeated ER-alpha promoter loading and resetting at TFF1.

P03372 GO:0000978 and GO:0045944. MCF-7 pS2 promoter occupancy time
courses (PMID 14675539) motivate an ordered cycle with a reset interval.
Use preactivated receptor dimers and lump coactivator recruitment into
p300 engagement, an assumed productive subset. Only the coactivated
state requests an induced share. A refractory site must reset before
rebinding. No deterministic oscillation or physical period is imposed.

Borrow site weight and capture kinetics from the RARB example. Assume
1 T each for cofactor residence and promoter reset. Shared p300 returns
intact and remains available to other loci. No extra acetyl transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l09_turnover import Access
from runs.contributions import l04_mnt as mnt, l07_auts2 as p, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class ESR1Cycle(Component):
    source = "PMID 14675539. One promoter unit traverses ordered occupancy states."
    receptor: Stock = reads_amount(U)
    p300: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    load = cycle(
        rate=binding * receptor * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, receptor), spend(1, vacant), form(1, occupied)],
    )
    engage = cycle(
        rate=recruitment * occupied * p300,
        per_cycle=[spend(1, occupied), spend(1, p300), form(1, active)],
    )
    clear = cycle(
        rate=turnover * active,
        per_cycle=[spend(1, active), form(1, receptor), form(1, p300), form(1, refractory)],
    )
    reopen = flow(source=refractory, target=vacant, rate=reset * refractory)


class TFF1Induction(mnt.MNTTemplate):
    source = "P03372. Count only transcripts assigned to the coactivator-positive state."


esr1 = cell.stock(nucleus, "active_esr1_dimers", U)
vacant = cell.stock(nucleus, "tff1_vacant", U)
bound = cell.stock(nucleus, "tff1_esr1", U)
active = cell.stock(nucleus, "tff1_esr1_p300", U)
resetting = cell.stock(nucleus, "tff1_resetting", U)
rna = cell.stock(nucleus, "tff1_induced_rna", U)
parts: tuple[Component, ...] = (
    ESR1Cycle(
        receptor=esr1, p300=p.p300, vacant=vacant, occupied=bound, active=active,
        refractory=resetting, opened=ac.opened, closed=ac.closed,
    ),
    TFF1Induction(
        productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
        available=active, message=rna,
    ),
    # The TFF1 cycle, the HSP90 chaperone cycle, the ATAD2 and BCAS3
    # contacts and the RUNX2 distal element of l04b_runx2_esr1 all draw
    # these dimers, so their one policy sits here with the declaration.
    Access(pool=esr1).named("active_esr1_dimer_access"),
)
# No added active receptor pulse in the generic cell.
start: dict[Stock, Quantity] = {
    esr1: 0 * U, vacant: 0.001 * U, bound: 0 * U, active: 0 * U, resetting: 0 * U, rna: 0 * U,
}
