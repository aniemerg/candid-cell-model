"""Conditional surface KATP pulse, separate from mitochondrial MITOK.

Seed closed channels in a compatible excitable cell. Compare potassium
efflux and Na/K pump work with ADP relief set to zero at equal initial
ATP and ADP. Each closed or open channel retains four SUR1 and four
Kir6.2 subunits. Passage preserves total potassium and spends no ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceKatp(Component):
    source = (
        "R03 Q09428 382609. PMID 29286281 human pancreatic KATP "
        "structure supports relief of Kir6.2 ATP inhibition by SUR1 "
        "MgADP binding. Assume preassembled stable channels, permissive "
        "lipid and Mg, rapid equilibrium and negligible sequestration. "
        "Use effective site occupancy with illustrative 1 U midpoints. "
        "Assume full relief at saturating ADP and equal opening and "
        "closing hazards of 1/T without inhibition. Borrow GIRK2 passage "
        "for a short outward driving force window. Omit SUR1 ATPase."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    relief = parameter(1, within=(0, 1))
    opening = parameter(1 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    passage = parameter(0.1 / (U * T), nonnegative=True)
    _inhibited = atp / (atp + 1 * U) * (1 - relief * adp / (adp + 1 * U))
    activate = flow(source=closed, target=opened, rate=opening * closed * (1 - _inhibited))
    deactivate = flow(source=opened, target=closed, rate=closure * opened)
    efflux = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


closed = cell.stock(cytosol, "surface_sur1_kir62_closed", U)
opened = cell.stock(cytosol, "surface_sur1_kir62_open", U)
channel = SurfaceKatp(closed=closed, opened=opened, atp=atp_c, adp=adp_c,
                      inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (channel,)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}
