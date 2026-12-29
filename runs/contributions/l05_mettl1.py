"""Trace a nuclear m7G46-positive tRNA-Phe cohort to cytosolic TRMT5.

Reactome R-HSA-6782286 and PMID 15861136 motivate active METTL1-WDR4.
Count a separately supplied G46, G37 cohort exported after methylation.
This selects a route for tracing and does not imply that XPOT detects
the mark or that other maturation orders are excluded. Distinguish
the mark from subsequent N1 methylation of G37 in l06_trmt5.

Vary the nuclear input at fixed generic XPOT cargo. Compare generic and
Phe deliveries, then TRMT5 release. Each transit holds one XPOT and
one Ran-GTP until hydrolysis. Count Phe RNA across unmodified, marked,
bound, docked and cumulative delivery. Methylation gives one SAH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_xpot as x
from runs.contributions.l06_trmt5 import precursor
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MarkAndExport(Component):
    source = (
        "Assume 1/T transfer at 1 U active complex and 4 U SAM, as "
        "for FTSJ1. Borrow XPOT transport, GTP hydrolysis and receptor "
        "recycling from l05_xpot. Share up to 2 pools/T across both clients."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    receptor_access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    ran_access = share(ran, capacity=ceiling * ran, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * bare * donor,
                 per_cycle=[move(1, bare, marked), move(1, donor, spent)], publish_extent=True)
    load = cycle(rate=binding * marked * receptor * ran,
                 per_cycle=[spend(1, receptor), spend(1, ran), move(1, marked, bound)])
    cross = flow(source=bound, target=docked, rate=transit * bound)
    release = cycle(rate=(basal + hydrolysis * gap) * docked,
                    per_cycle=[move(1, docked, delivered), form(1, receptor), form(1, gdp),
                               form(1, phosphate)], publish_extent=True)


active = cell.stock(nucleus, "active_mettl1_wdr4", U)
bare = cell.stock(nucleus, "phe_trna_g46", U)
marked = cell.stock(nucleus, "phe_trna_m7g46", U)
bound = cell.stock(nucleus, "xpot_ran_gtp_phe_trna", U)
docked = cell.stock(cytosol, "xpot_ran_gtp_phe_trna", U)
route = MarkAndExport(enzyme=active, bare=bare, marked=marked, donor=sam, spent=sah,
                      receptor=x.receptor, ran=x.ran_gtp, bound=bound, docked=docked,
                      gap=x.gap, gdp=x.ran_gdp, phosphate=x.phosphate_c, delivered=precursor)
supply = synthesis(active, 0.1 * U / T, source="Assume steady nuclear assembly at 1 U active enzyme.")
loss = degradation(active, 0.1 / T, source="Borrow TRMT5 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, marked: 0 * U, bound: 0 * U, docked: 0 * U}
