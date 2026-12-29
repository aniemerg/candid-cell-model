"""Compare GLUT4 exposure and glucose entry after a finite adipocyte
TC10-GTP pulse with matched mobile GLUT4. Count docked toward GTP-TC10
and exocyst. Each reset retains GDP on TC10 and releases phosphate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_trarg1 import mobile, held
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Tc10Tether(Component):
    source = (
        "P17081 RHEA:19669 and PMID 10445846. PMID 12687004 supports "
        "TC10-dependent Exo70 recruitment in insulin-responsive adipocytes. "
        "Assume accessible Exo70 in one shared exocyst per GTP-TC10. "
        "Transfer tether to GLUT4 before existing SNARE fusion. Borrow "
        "MYO1C partner association and release, exocyst capture and a "
        "1 T reset lifetime absorbing GAP input. Buffer water and proton. "
        "No replacement or exchange during this preloaded switch pulse."
    )
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    switch_access = share(active, capacity=ceiling * active, grant=proportional)
    site_access = share(docked, capacity=ceiling * docked, grant=proportional)
    reset = cycle(rate=hydrolysis * active,
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)
    dock = cycle(rate=association * active * sites,
                 per_cycle=[move(1, active, docked), spend(1, sites)])
    release = cycle(rate=departure * docked,
                    per_cycle=[move(1, docked, active), form(1, sites)])
    handoff = cycle(rate=capture * docked * cargo,
                    per_cycle=[move(1, docked, active), move(1, cargo, tethered)], publish_extent=True)


active = cell.stock(cytosol, "surface_rhoq_gtp", U)
resting = cell.stock(cytosol, "surface_rhoq_gdp", U)
docked = cell.stock(cytosol, "rhoq_gtp_exocyst", U)
parts: tuple[Component, ...] = (
    Tc10Tether(active=active, resting=resting, sites=free, docked=docked,
               cargo=mobile, tethered=held, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U, resting: 0 * U, docked: 0 * U}
