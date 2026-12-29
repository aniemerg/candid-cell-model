"""Activator occupancy and RB1 masking in an optional late-G1 cohort.

CPX-1973 describes E2F3-DP1 at active promoters. Count preformed sets
without resolving (0) multiplicities. Human promoter occupancy (PMID
10766737) distinguishes activating E2Fs from E2F4/p130 repression.
PMC400446 reports E2F-dependent Tip60 recruitment in late G1. Use that
family-level observation as a hypothesis for E2F3, with no claim of a
direct interaction. RB1 can mask activation without evicting DNA-bound
factor. This is a conditional competition model, not a cell phase switch.

Add 1 U of activator for the optional cohort. One U of synthetic sites,
one RB1 per occupied set and the common reader association/release
timescales are assumptions. Conserve the short-lived experimental pools.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs import accessibility as ac
from runs.contributions import l07_nua4 as signal
from runs.nuclear_inventory import cell, nucleus


class E2FOccupancy(Component):
    source = "CPX-1973. Assume open fraction gates binding and RB1 release precedes DNA exit."
    factor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    rb: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    masking = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    occupy = cycle(
        rate=binding * factor * ac.recruitable.of(available, opened, closed),
        per_cycle=[spend(1, factor), spend(1, available), form(1, active)],
    )
    vacate = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, factor), form(1, available)],
    )
    mask = cycle(
        rate=masking * rb * active,
        per_cycle=[spend(1, rb), spend(1, active), form(1, masked)],
    )
    unmask = cycle(
        rate=release * masked,
        per_cycle=[spend(1, masked), form(1, rb), form(1, active)],
    )


class Tip60Recruitment(Component):
    source = "PMC400446. Share reporter capacity with YEATS4, using the same dispersal process."
    active: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)
    enrich = flow(source=available, target=local, rate=recruitment * active * available)


factor = cell.stock(nucleus, "e2f3_dp1", U)
sites = cell.stock(nucleus, "free_e2f_sites", U)
active = cell.stock(nucleus, "active_promoter_e2f3", U)
rb1 = cell.stock(nucleus, "available_rb1", U)
masked = cell.stock(nucleus, "rb1_e2f3_promoter", U)
start: dict[Stock, Quantity] = {
    factor: 0 * U, sites: 1 * U, active: 0 * U, rb1: 1 * U, masked: 0 * U,
}
occupancy = E2FOccupancy(
    factor=factor, available=sites, opened=ac.opened, closed=ac.closed,
    active=active, rb=rb1, masked=masked,
)
tip60 = Tip60Recruitment(active=active, available=signal.nua4_available, local=signal.nua4_local)
parts: tuple[Component, ...] = (occupancy, tip60)
