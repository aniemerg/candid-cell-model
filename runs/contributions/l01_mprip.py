"""At equal NUAK2 and ROCK2 vary filament availability. Compare
light-chain phosphate release and NUAK2 retention of phosphatase.

Count each localized set once toward PP1, MYPT1, MPRIP and existing
polymer. Release restores all partners. No transfer of hepatocyte
half-lives to the smooth muscle pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_nuak2 import mrip
from runs.contributions.l02_mypt1 import active, modified, plain, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StressFiberTargeting(Component):
    source = (
        "PMID 16257966 vascular smooth muscle cells, M-RIP targets "
        "myosin phosphatase to stress fibers. Use accessible ACTB "
        "polymer as cortical stress fiber proxy. Assume NUAK2-like "
        "1/(U² T) capture and 0.5/T release. Assign twofold local "
        "encounter gain over mobile MYPT1. Water buffered."
    )
    adaptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * adaptor * enzyme * track,
                 per_cycle=[move(1, enzyme, local), spend(1, adaptor), spend(1, track)])
    leave = cycle(rate=off * local,
                  per_cycle=[move(1, local, enzyme), form(1, adaptor), form(1, track)])
    reset = cycle(rate=activity * local * marked,
                  per_cycle=[move(1, marked, bare), form(1, pi)], publish_extent=True)


local = cell.stock(cytosol, "stress_fiber_mprip_mypt1_pp1", U)
parts: tuple[Component, ...] = (
    Access(pool=mrip).named("mrip_access"),
    StressFiberTargeting(adaptor=mrip, enzyme=active, track=filament, local=local,
                         marked=modified, bare=plain, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {local: 0 * U}
