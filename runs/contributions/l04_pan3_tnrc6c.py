"""Mol Cell S1097276513005108. The PAN3 dimer interface binds
TNRC6C in human cells. Test this recruitment on miR-106-bound
VAPA. Supply an optional 200-A cohort instead of the corresponding
80-A VAPA input. Keep ATP binding permissive without assigning ATP
hydrolysis. Borrow PABP occupancy and tail lengths from l04_pan2.
One PAN2 and two PAN3 are withheld from ALDH2 until release.
Count one message and one AGO2:guide:TNRC6C each in recognized
and docked, retaining both in l06_vapa.bound at handoff.
One full pass to l04_cnot9 short RNA yields 120 + 68 AMP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_pan2 as pan, l06_vapa as vapa
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GuidedPan(Component):
    source = "Split ALDH2 2 T shortening into unit encounter and 1 T effective processive trim."
    enzyme: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * enzyme * target,
                 per_cycle=[move(1, target, bound), spend(1, enzyme)])
    trim = cycle(rate=turnover * bound,
                 per_cycle=[move(1, bound, product), form(1, enzyme), form(120, amp)],
                 publish_extent=True)


long, recognized, docked = states = tuple(
    cell.stock(cytosol, "vapa_a200_" + name, U) for name in ("free", "mir106", "mir106_pan")
)
parts: tuple[Component, ...] = (
    Access(pool=pan.active).named("pan2_pan3_access"),
    Access(pool=recognized).named("vapa_long_guide_access"),
    # Match l06_vapa guide exchange.
    CapPartner(cap=long, partner=vapa.ready, occupied=recognized,
               association=1 / (U * T), dissociation=1 / T).named("vapa_long_mir106"),
    GuidedPan(enzyme=pan.active, target=recognized, bound=docked, product=vapa.bound, amp=pan.products.amp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
