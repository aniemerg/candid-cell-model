"""Resolve Eps15R nuclear partition and alternative FCHO1 priming.

Q9UBC2, PMID 11777906 distinguishes the nuclear population of
Eps15R from Eps15. PMC4921775 supports transient FCHO/Eps15/R/AP2
assemblies. Model independent competing sites for the two paralogs
on a finite FCHO1 cohort. Do not assign direct cadherin binding.

Vary nuclear return at fixed total Eps15R and compare mobile EPS15
and AP2 delivery to EPN3 coats. Count Eps15R in both compartments
and both pit states. Each pit state retains one FCHO1 and primed
also holds one AP2 until release or transfer to the mature coat.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_eps15 import scaffold, EarlyPit
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_fcho1 import free, coated, competent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AlternativePriming(Component):
    source = (
        "Assume symmetric 2 T exchange between nuclear and mobile "
        "cohorts. Match FCHO1 priming rates of 1/(U T) and 2 T dwell."
    )
    nuclear: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ap2: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    inward = parameter(0.5 / T, nonnegative=True)
    outward = parameter(0.5 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=mobile, target=nuclear, rate=inward * mobile)
    leave = flow(source=nuclear, target=mobile, rate=outward * nuclear)
    prime = cycle(rate=bind * site * ap2, per_cycle=[move(1, site, primed), spend(1, ap2)])
    release = cycle(rate=off * primed, per_cycle=[move(1, primed, site), form(1, ap2)])
    handoff = cycle(rate=bind * primed * lattice,
                    per_cycle=[move(1, primed, site), move(1, lattice, mature)], publish_extent=True)


nuclear = cell.stock(nucleus, "nuclear_eps15l1", U)
mobile, site, primed = (cell.stock(cytosol, name, U) for name in (
    "mobile_eps15l1", "fcho1_eps15l1", "fcho1_eps15l1_ap2",
))
parts: tuple[Component, ...] = (
    Access(pool=scaffold).named("fcho1_paralog_access"),
    # Pit binding, nuclear return and the REPS2 EH domain in
    # l01_reps2_eps15l1 all draw this mobile pool.
    Access(pool=mobile).named("mobile_eps15l1_access"),
    Access(pool=site).named("fcho1_eps15l1_access"),
    Access(pool=primed).named("eps15l1_ap2_access"),
    EarlyPit(scaffold=scaffold, mobile=mobile, bound=site).named("eps15l1_pit"),
    AlternativePriming(nuclear=nuclear, mobile=mobile, site=site, ap2=free,
                       primed=primed, lattice=coated, mature=competent),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nuclear, mobile, site, primed)}
