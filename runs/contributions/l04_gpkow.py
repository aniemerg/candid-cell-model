"""OPM-P22694-Q92917. PMID 21880142 reports C-beta2 interaction,
PKA phosphorylation in vitro and higher RNA recovery for the double
nonphosphorylatable GPKOW variant (Fig 6). Assign the S27/T316 pair
to the nuclear fraction of active PKA beta as a scenario. PMID 25296192
supports human GPKOW involvement in splicing and association with DHX16.
Assume rapid RNA engagement at priming, with half relative contribution
after modification. Neither this ratio nor the stage effect was measured.

Compare matched active beta with and without nuclear entry for Raptor
phosphorylation and Aquarius substrate. Include nuclear kinase in beta
totals. Free plus marked GPKOW stays fixed. Count two phosphates on
marked GPKOW. Existing DHX16 cycle retains all material accounting.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, move, parameter, reads_amount, reads_flow
from runs.contributions import l04_priming as splice, l09_prkacb as pka
from runs.nuclear_inventory import cell, nucleus


class GpkowResponse(Component):
    source = "Borrow Raptor transfer and buffered phosphatase recovery, assume 1 T shuttling."
    cytosolic: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    priming: Flow = reads_flow(U / T)
    inward = parameter(1 / T, nonnegative=True)
    outward = parameter(1 / T, nonnegative=True)
    relative = parameter(0.5, within=(0, 1))
    enter = flow(source=cytosolic, target=nuclear, rate=inward * cytosolic)
    leave = flow(source=nuclear, target=cytosolic, rate=outward * nuclear)
    mark = cycle(
        rate=pka.switch.transfer * nuclear * free * atp,
        per_cycle=[move(1, free, marked), move(2, atp, adp)], publish_extent=True,
    )
    reset = cycle(rate=pka.switch.reset * marked,
                  per_cycle=[move(1, marked, free), form(2, pi)])
    assist = control(target=priming, replace=priming.baseline * (free + relative * marked) / (1 * U))


nuclear = cell.stock(nucleus, "mobile_pka_beta", U)
free = cell.stock(nucleus, "free_gpkow", U)
marked = cell.stock(nucleus, "gpkow_ps27_pt316", U)
parts: tuple[Component, ...] = (
    GpkowResponse(cytosolic=pka.active, nuclear=nuclear, free=free, marked=marked,
                  atp=pka.atp_c, adp=pka.adp_c, pi=pka.phosphate_c, priming=splice.priming.prime),
)
start: dict[Stock, Quantity] = {nuclear: 0 * U, free: 1 * U, marked: 0 * U}
