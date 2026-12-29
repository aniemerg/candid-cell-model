"""R-HSA-9922998. Two phosphorylated CLOCK-BMAL1 dimers occupy E1E2.

Mouse inference. Assume matched pairs of either active CLOCK or competent
phospho-NPAS2 dimers. Mixed occupancy is unresolved. Recruit one CREBBP
and one KMT2A set per tandem footprint as at DBP. The same PER2 site
cannot simultaneously undergo SIRT1 reset or ZNF704 repression. The
existing 1 U PER2 capacity can claim at most a third of PER weight
through l07_clock. CRY and PER block activity of occupied templates
in rapid equilibrium. Count docked and productive footprints twice in
each corresponding dimer balance and once for the PER2 promoter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_dbp as db, l07_znf704 as locus
from runs.contributions.l07_npas2 import pair
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TandemBinding(Component):
    source = "R-HSA-9922998. Assume concerted 1 T binding at 1 U dimer, 2 T residence like DBP."
    dimer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=k * dimer * dimer * site,
                 per_cycle=[spend(2, dimer), spend(1, site), form(1, docked)])
    release = cycle(rate=off * docked,
                    per_cycle=[form(2, dimer), form(1, site), spend(1, docked)])


clock = cell.stock(nucleus, "per2_two_clock_bmal1", U)
npas = cell.stock(nucleus, "per2_two_npas2_bmal1", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=pair).named("npas2_bmal1_access"),
    TandemBinding(dimer=db.clock_bmal1, site=locus.vacant, docked=clock).named("per2_clock_pair"),
    TandemBinding(dimer=pair, site=locus.vacant, docked=npas).named("per2_npas_pair"),
    RemodelerAccess(pool=clock).named("per2_clock_access"),
    RemodelerAccess(pool=npas).named("per2_npas_access"),
    db.DbpRecruitment(docked=clock, mll=db.kmt2a, cbp=db.crebbp, active=locus.clock_site).named("per2_clock_load"),
    db.DbpRecruitment(docked=npas, mll=db.kmt2a, cbp=db.crebbp, active=locus.npas_site).named("per2_npas_load"),
)
start: dict[Stock, Quantity] = {clock: 0 * U, npas: 0 * U}
