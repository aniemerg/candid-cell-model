"""CPX-26447, PMID 39068178 and doi:10.1038/s41586-023-06049-w.
Model one SNIP1, BUD13 and RBMX2 per RES complex. Treat occupancy
on an already assembled B-act-IV cohort as an optional final interval
before PRP2 remodeling. Assume displacement to the free pool at this
step. Earlier association, finer departure times and transcript-specific
retention remain unresolved. The direct branch buffers RES.

Compare matched SNIP1 and RBMX2 pulses with and without BUD13 for
DHX16 availability to minor splicing. Count each trimer in free or
held, and each held opportunity with its upstream DHX16, AQR, CDC40,
SYF2 and PRP19 tetramer. Only the occupied branch releases the trimer.
One ATP per remodeling on either branch, never both on the same input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_priming as upstream
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ResPriming(Component):
    source = "Assume 1 T trimer assembly and 0.5 T capture at unit partners. Match PRP2 transfer."
    snip: Stock = reads_amount(U)
    bud: Stock = reads_amount(U)
    rbm: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * snip * bud * rbm,
                 per_cycle=[move(1, snip, trimer), spend(1, bud), spend(1, rbm)])
    bind = cycle(rate=binding * fourth * trimer,
                 per_cycle=[move(1, fourth, held), spend(1, trimer)])
    remodel = cycle(
        rate=upstream.priming.remodeling * held * atp * (cofactor + upstream.priming.relative * modified) / (1 * U),
        per_cycle=[move(1, held, intermediate), form(1, trimer), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


snip, bud, rbm, trimer, held = (
    cell.stock(nucleus, name, U) for name in (
        "free_snip1", "free_bud13", "free_rbmx2", "available_res_trimer", "res_bound_bact_iv",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=upstream.fourth).named("res_bact_iv_access"),
    ResPriming(snip=snip, bud=bud, rbm=rbm, trimer=trimer, fourth=upstream.fourth, held=held,
               intermediate=upstream.intermediate, cofactor=upstream.gpkow.free, modified=upstream.gpkow.marked,
               atp=upstream.energy.atp_c, adp=upstream.energy.adp_c, pi=upstream.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (snip, bud, rbm, trimer, held)}
