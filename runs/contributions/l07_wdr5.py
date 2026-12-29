"""R-HSA-9944456 and R-HSA-5225602. A shared WDR5 pool.

PMID 18378692 supports a CHD8 association. PMIDs 16878130 and 15960975
motivate competing MLL1 incorporation. PMID 22231400 supports direct
binding of WDR5 to symmetric H3R2me2. Resolve dissociation independently
of CHD8 so the Tudor-independent histone route in l07_h3r2s can compete
even without that motor. Model RBBP5, ASH2L and DPY30 as one RAD set.

Compare equal KMT2A with and without H3R2me2s. Occupied WDR5 must
release before WRAD can reassemble or CHD8 can bind. Count WDR5 in
bound, free, histone-held and intact WRAD states. Existing KMT2A supply
and loss still carry one complete WRAD complement per complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_chd8 import chd8
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2b import free_a, kmt2a
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class WdrExchange(Component):
    source = "Assume 20 T mean dissociation like intact lifetime, 1 T recovery at unit partners."
    original: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    rad: Stock = reads_amount(U)
    dissociation = parameter(0.05 / T, nonnegative=True)
    return_rate = parameter(1 / (U * U * T), nonnegative=True)
    partition = cycle(rate=dissociation * original,
                      per_cycle=[spend(1, original), form(1, free), form(1, released), form(1, rad)])
    recover = cycle(rate=return_rate * free * released * rad,
                    per_cycle=[form(1, original), spend(1, free), spend(1, released), spend(1, rad)])


class WdrContact(BAF45Binding):
    source = "Assume equal 1/(U T) capture and 2 T residence to isolate partner competition."


bound = cell.stock(nucleus, "chd8_wdr5", U)
rad = cell.stock(nucleus, "free_rbbp5_ash2l_dpy30_sets", U)
wdr5 = cell.stock(nucleus, "free_wdr5", U)
parts: tuple[Component, ...] = (
    WdrExchange(original=kmt2a, free=wdr5, released=free_a, rad=rad),
    WdrContact(scaffold=chd8, partner=wdr5, assembled=bound).named("chd8_wdr5_contact"),
    # WRAD recovery, the CHD8 contact and SET1A core assembly
    # (l04_set1a) all draw free WDR5, so its one policy sits here
    # with the owner.
    RemodelerAccess(pool=wdr5).named("free_wdr5_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, rad: 0 * U, wdr5: 0 * U}
