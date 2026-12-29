"""NAB1 repression on an EGR1-loaded EP300 promoter reporter.

Q13506 GO:0045892. HepG2 reporter experiments in PMC5417816 associate
SUMO-competent NAB1 with greater inhibition of EGR1 on an EP300 promoter.
Count only repression-competent NAB1. Assume reversible masking leaves
EGR1 promoter-bound. The reporter measures a Pol II completion share,
not native EP300 production, which already has an owner in l07_auts2.

Borrow the MNT reporter scale of 0.01 U background locus weight and a
1/T initial masking hazard at one U NAB1. Use a 2 T mean lifetime for
the repressed state. Both protein cohorts are closed over the short run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class EGRMask(Component):
    source = "Q13506. One effective NAB1 unit per promoter-associated EGR1."
    repressor: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=binding * repressor * exposed,
        per_cycle=[spend(1, repressor), spend(1, exposed), form(1, masked)],
    )
    unbind = cycle(
        rate=release * masked,
        per_cycle=[spend(1, masked), form(1, repressor), form(1, exposed)],
    )


class Nab1Access(Component):
    source = (
        "The reporter mask and the EGR1 gene mask (l04_egr1_auto) both draw "
        "competent NAB1. Proportional grants under two pool turnovers per T, "
        "illustrative. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


class EP300Reporter(mnt.MNTTemplate):
    source = "PMC5417816. Use exposed EGR1 as the weight of a conditional promoter reporter."


nab1 = cell.stock(nucleus, "competent_nab1", U)
exposed = cell.stock(nucleus, "reporter_egr1", U)
masked = cell.stock(nucleus, "reporter_egr1_nab1", U)
rna = cell.stock(nucleus, "ep300_promoter_reporter_rna", U)
occupancy = EGRMask(repressor=nab1, exposed=exposed, masked=masked)
reporter = EP300Reporter(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=exposed, message=rna,
)
parts: tuple[Component, ...] = (occupancy, reporter, Nab1Access(pool=nab1).named("competent_nab1_access"))
start: dict[Stock, Quantity] = {nab1: 1 * U, exposed: 0.01 * U, masked: 0 * U, rna: 0 * U}
