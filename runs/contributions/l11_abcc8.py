"""Conditional surface KATP pulse, separate from mitochondrial MITOK.

Seed closed channels in a compatible excitable cell. Compare potassium
efflux and Na/K pump work with ADP relief set to zero at equal initial
ATP and ADP. Each closed or open channel retains four SUR1 and four
Kir6.2 subunits. Include each occupied channel in both subunit totals
and weight by occupancy in ATP totals. Passage consumes no ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceKatp(Component):
    source = (
        "R03 Q09428 382609. PMID 29286281 human pancreatic KATP "
        "structure supports relief of Kir6.2 ATP inhibition by SUR1 "
        "MgADP binding. Assume preassembled stable channels, permissive "
        "lipid and Mg, rapid MgADP sensing with negligible ADP "
        "sequestration. Approximate relief as reduced ATP capture. "
        "Assume full relief at saturating ADP and equal opening and "
        "closing hazards of 1/T without inhibition. Borrow GIRK2 passage "
        "for a short outward driving force window. Omit SUR1 ATPase."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    relief = parameter(1, within=(0, 1))
    opening = parameter(1 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    passage = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=closed, target=opened, rate=opening * closed)
    deactivate = flow(source=opened, target=closed, rate=closure * opened)
    efflux = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


closed = cell.stock(cytosol, "surface_sur1_kir62_closed", U)
opened = cell.stock(cytosol, "surface_sur1_kir62_open", U)
channel = SurfaceKatp(closed=closed, opened=opened,
                      inside=potassium_in, outside=potassium_out)


class InhibitoryContact(Component):
    source = (
        "R-HSA-265682 four ATP in the saturated closed channel. "
        "PMC2442177 multiple gating models. Choose preferential "
        "binding to closed channels in the limiting case where "
        "any ATP occupancy prevents reopening. Four equivalent "
        "sites with statistical multiplicities. Assume individual "
        "1/(U T) capture and 1/T release for the original 1 U "
        "site scale. SUR1 ADP midpoint 1 U. No ATP hydrolysis."
    )
    lower: Stock = reads_amount(U)
    upper: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * lower * atp * (1 - channel.relief * adp / (adp + 1 * U)),
                 per_cycle=[move(1, lower, upper), spend(1, atp)], publish_extent=True)
    unbind = cycle(rate=release * upper, per_cycle=[move(1, upper, lower), form(1, atp)])


sites = (closed, *(cell.stock(cytosol, f"surface_sur1_kir62_closed_{i}_atp", U) for i in range(1, 5)))
parts: tuple[Component, ...] = (
    channel,
    *(InhibitoryContact(lower=sites[i], upper=sites[i+1], atp=atp_c, adp=adp_c,
                        capture=(4-i) / (U * T), release=(i+1) / T).named(f"katp_site_{i+1}")
      for i in range(4)),
    *(Access(pool=s, ceiling=5 / T).named(f"katp_state_{i}_access")
      for i, s in enumerate(sites[:-1])),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*sites, opened)}
