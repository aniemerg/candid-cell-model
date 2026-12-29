"""Q9Y281 and P53667, PMC3935456 supports family Ser3 regulation
and PMC2772566 supports muscle CFL2-dependent filament loss. Borrow
the inhibitory direction and LIMK1 recognition from cofilin-1 in a
cardiac pulse. Assume accessible ADP filaments before tropomyosin
decoration and buffered monomer exchange factors. No action on
completed seven-actin units or the separate ACTB pool.

Compare thin-unit formation with variable Thr508-active LIMK1. Count
released ADP-actin as one ACTC1 and one bound adenylate until exchange.
Each recharge swaps bound ADP for soluble ATP. Polymerization and Pi
release remain in l01_actc1. Total CFL2 is fixed for this short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_actc1 import mature, monomer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_rock2 import activated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleCofilin(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    recharged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Borrow LIMK1 transfer and dilute net disassembly from l12_limk1.
    # Assume unit-input exchange matches cardiac incorporation at 1/T.
    activity = parameter(1 / (U * U * T), nonnegative=True)
    loss = parameter(0.1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    disassemble = flow(source=polymer, target=released, rate=loss * free * polymer, publish_total=True)
    recharge = cycle(rate=exchange * released * atp,
                     per_cycle=[move(1, released, recharged), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "free_cfl2", U)
marked = cell.stock(cytosol, "cfl2_pser3", U)
released = cell.stock(cytosol, "adp_actc1", U)
parts: tuple[Component, ...] = (
    MuscleCofilin(free=free, marked=marked, kinase=activated, polymer=mature, released=released,
                  recharged=monomer, atp=atp_c, adp=adp_c),
    # LIMK1 marking here and muscle LIM protein pairing (l01b_csrp3_cfl2) both draw on free CFL2.
    Access(pool=free).named("free_cfl2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, marked, released)}
