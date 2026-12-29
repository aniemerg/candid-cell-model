"""Muscle-like pulse of preloaded RAB13 with available MICAL-L2–ACTN4.

At fixed mobile GLUT4 compare GTP-loaded and GDP-loaded pulses. Count
peripheral cargo in both switch and GLUT4 totals. Each reset forms Pi
and retains GDP. Follow existing surface GLUT4 and glucose exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_trarg1 import mobile, held
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalCapture(Component):
    source = (
        "P51153 RHEA:19669 and PMC4694764 muscle cell evidence for "
        "GLUT4 localization via insulin-activated Rab13, MICAL-L2 and "
        "ACTN4. Assume abundant effectors and one preloaded switch per "
        "vesicle equivalent. Hypothesize handoff to free exocyst before "
        "SNARE pairing. Reset on handoff or abort, no replenishment "
        "over this pulse. Borrow l01_rhoq association and reset scales "
        "and a two-pools/T allocation limit. Water and protons buffered."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    exocyst: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    use = share(active, capacity=limit * active, grant=proportional)
    access = share(captured, capacity=limit * captured, grant=proportional)
    reset = cycle(rate=hydrolysis * active,
                  per_cycle=[move(1, active, inactive), form(1, pi)])
    capture = cycle(rate=association * active * cargo,
                    per_cycle=[move(1, active, captured), spend(1, cargo)])
    abort = cycle(rate=hydrolysis * captured,
                  per_cycle=[move(1, captured, inactive), form(1, cargo), form(1, pi)])
    tether = cycle(rate=handoff * captured * exocyst,
                   per_cycle=[move(1, captured, inactive), move(1, exocyst, tethered), form(1, pi)],
                   publish_extent=True)


active = cell.stock(cytosol, "cortical_rab13_gtp", U)
inactive = cell.stock(cytosol, "cortical_rab13_gdp", U)
captured = cell.stock(cytosol, "rab13_gtp_cortical_glut4", U)
route = CorticalCapture(active=active, inactive=inactive, cargo=mobile, captured=captured,
                        exocyst=free, tethered=held, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U, captured: 0 * U}
