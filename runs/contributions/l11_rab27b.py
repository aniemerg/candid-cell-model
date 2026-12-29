"""Route a finite internal MVB pulse to the VAMP5-ready peripheral pool.

Count internal + ready + extracellular cargo and GDP + GTP forms of
Rab27B separately. Only delivery changes cargo availability for VAMP5.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_vamp5 import cargo
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab3gap1 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeripheralDelivery(Component):
    source = (
        "O00194 RHEA:19669, PMID 18559336 recombinant Rab3GEP exchanges "
        "Rab27B. Ostrowski et al., Nat Cell Biol 2010, MVE redistribution "
        "and exosome secretion in HeLa. Assume net exchange under excess "
        "GTP and effective peripheral transfer at one event/T at unit "
        "partners. Assume 10 T active lifetime including unresolved GAPs. "
        "Water buffered. Fixed Rab total for a short cargo pulse."
    )
    exchange_factor: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=exchange * exchange_factor * off * donor,
                     per_cycle=[move(1, off, on), move(1, donor, displaced)])
    hydrolyze = cycle(rate=reset * on, per_cycle=[move(1, on, off), form(1, pi)])
    deliver = flow(source=internal, target=ready, rate=transfer * on * internal, publish_total=True)


internal = cell.stock(cytosol, "internal_secretory_mvb_cargo", U)
inactive = cell.stock(cytosol, "rab27b_gdp", U)
active = cell.stock(cytosol, "mvb_rab27b_gtp", U)
route = PeripheralDelivery(exchange_factor=gef, off=inactive, on=active, donor=gtp,
                           displaced=gdp, pi=phosphate_c, internal=internal, ready=cargo)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {internal: 0 * U, inactive: 0 * U, active: 0 * U}
