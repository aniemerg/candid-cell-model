"""R-HSA-9993697, PMID 41023246. Extend the one-arm units of
l01_dnaaf9 and l12_dnah11. Resolve one spent DNAAF9:ARL3-GTP
pair per arm rather than charging the entire axonemal repeat to
each arm. Assume this complex reaches accessible RP2 at the base.
Borrow RP2-assisted reset from UNC119B as a hypothesis. Release
DNAAF9 into the cilium before effective return to the cytosol.

Vary available RP2 and compare renewed DNAAF9 packaging and UNC119B
recovery. Include both intermediates in RP2, ARL3 and DNAAF9 totals.
One GTP already on ARL3 becomes one bound GDP plus phosphate. The
original outer arm remains delivered. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dnaaf9 import spent
from runs.contributions.l12_rp2 import rp2, cilium, inactive, phosphate_c
from runs.contributions.l12_shulin import shulin
from runs.nuclear_inventory import cell


class ShulinRecycling(Component):
    source = "Use l12_rp2 capture, hydrolysis and release scales. Assume 1 T return with basal transport implicit."
    gap: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    hydrolysis = parameter(4 / T, nonnegative=True)
    separation = parameter(4 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * gap * spent, per_cycle=[move(1, spent, before), spend(1, gap)])
    reset = cycle(rate=hydrolysis * before, per_cycle=[move(1, before, after), form(1, pi)], publish_extent=True)
    release = cycle(rate=separation * after,
                    per_cycle=[move(1, after, inactive), form(1, released), form(1, gap)])
    recycle = flow(source=released, target=free, rate=transit * released, publish_total=True)


before, after, released = (
    cell.stock(cilium, name, U) for name in ("rp2_arl3_gtp_dnaaf9", "rp2_arl3_gdp_dnaaf9", "released_dnaaf9")
)
parts: tuple[Component, ...] = (
    ShulinRecycling(gap=rp2, spent=spent, before=before, after=after, pi=phosphate_c,
                    inactive=inactive, released=released, free=shulin),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (before, after, released)}
