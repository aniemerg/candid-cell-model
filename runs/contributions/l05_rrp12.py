"""Q5JTH9, PMID 36321656 human nucleoplasmic pre-40S structures.
Resolve the RRP12-supported head rearrangement before late SLX9
recruitment. Capture denotes commitment of a retained RRP12 cohort,
not the time of first binding. Lump CK1 and uS2 availability into
progression. Assume return of RRP12 at SLX9 loading.

Turn off direct l04_slx9 capture for a resolved pulse. At equal
SLX9 supply vary RRP12 and compare RIOK2 loading and cytosolic
arrival. Include each intermediate in pre-40S and RRP12 totals
until transfer of one particle to the existing SLX9 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_slx9 as s
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rrp12Scaffold(Component):
    source = "Match SLX9 capture at 2/(U T) for both factors. Assume 1 T head rearrangement."
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    encounter = parameter(2 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    retain = cycle(rate=encounter * factor * precursor,
                   per_cycle=[move(1, precursor, held), spend(1, factor)])
    reposition = flow(source=held, target=ready, rate=transit * held)
    handoff = cycle(rate=encounter * ready * partner,
                    per_cycle=[move(1, ready, product), spend(1, partner), form(1, factor)], publish_extent=True)


factor, held, ready = (cell.stock(nucleus, name, U) for name in (
    "available_rrp12", "rrp12_pre40s", "rrp12_pre40s_repositioned",
))
parts: tuple[Component, ...] = (
    Rrp12Scaffold(factor=factor, precursor=s.ss.immature, held=held,
                  ready=ready, partner=s.available, product=s.bound),
    Access(pool=factor).named("rrp12_access"),
    Access(pool=s.available).named("slx9_access"),
    synthesis(factor, 0 * U / T, source="Optional nuclear RRP12 input."),
    degradation(factor, 0.05 / T, source="Borrow free RIOK2 lifetime."),
)
start: dict[Stock, Quantity] = {s0: 0 * U for s0 in (factor, held, ready)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rrp12 = measured_lifetime("RRP12", factor)
parts = life_rrp12.renew(parts)
start.update(life_rrp12.start)
