"""Compare AP2 recycling at matched coated patch and GAPVD1 inputs.

Count coated, engaged and primed in the membrane balance. Engaged
contains one GDP and GAPVD1, primed holds one GTP. Each completed
delivery releases two Pi, one from AP2 and one from switch reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_phax import pp2a
from runs.contributions.l08_mcc import early
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gapvd1 import coated, free, gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PatchAccess(Component):
    source = "Limit AAK1, Rab5 isoforms and free GEF retirement to two pools/T."
    vesicle: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    cargo_access = share(vesicle, capacity=ceiling * vesicle, grant=proportional)
    factor_access = share(factor, capacity=ceiling * factor, grant=proportional)


class Rab5Delivery(Component):
    source = (
        "P51148 RHEA:19669 PMID 17562788. Extrapolate Rab5-dependent "
        "AP2 release (PMC2575790) and EEA1 fusion (doi:10.1038/28879) "
        "to RAB5C and RAB5B (P61020 RHEA:19669). PMC2781588 "
        "supports overlapping early uptake functions but isoform "
        "differences in later EGFR sorting. Borrow equal rates only "
        "through fusion. Assume shared GAPVD1, PP2A-B55 and "
        "EEA1, rapid GTP hydrolysis after fusion into a membrane with "
        "resident Rab5. Only incoming Rab5 is counted as a reusable "
        "protein pulse. Match l11_gapvd1 encounter and release scales, "
        "1 T fusion delay and two pools/T proportional access."
    )
    vesicle: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * vesicle * factor * inactive,
                 per_cycle=[move(1, vesicle, engaged), spend(1, factor), spend(1, inactive)])
    leave = cycle(rate=release * engaged,
                  per_cycle=[move(1, engaged, vesicle), form(1, factor), form(1, inactive)])
    uncoat = cycle(rate=exchange * engaged * donor * phosphatase * 2 / (1 * U + phosphatase),
                   per_cycle=[move(1, engaged, primed), move(1, donor, displaced),
                              form(1, factor), form(1, adaptor), form(1, pi)], publish_extent=True)
    fuse = cycle(rate=completion * primed,
                 per_cycle=[move(1, primed, target), form(1, inactive), form(1, pi)], publish_extent=True)


inactive = cell.stock(cytosol, "rab5c_gdp", U)
engaged = cell.stock(cytosol, "ap2_gapvd1_rab5c_gdp", U)
primed = cell.stock(cytosol, "rab5c_gtp_primed_patch", U)
inactive_b = cell.stock(cytosol, "rab5b_gdp", U)
engaged_b = cell.stock(cytosol, "ap2_gapvd1_rab5b_gdp", U)
primed_b = cell.stock(cytosol, "rab5b_gtp_primed_patch", U)
access = PatchAccess(vesicle=coated, factor=gef)
route = Rab5Delivery(vesicle=coated, factor=gef, inactive=inactive, engaged=engaged, primed=primed,
                     target=early, adaptor=free, donor=gtp, displaced=gdp, phosphatase=pp2a, pi=phosphate_c).named("rab5c_entry")
route_b = Rab5Delivery(vesicle=coated, factor=gef, inactive=inactive_b, engaged=engaged_b, primed=primed_b,
                       target=early, adaptor=free, donor=gtp, displaced=gdp, phosphatase=pp2a, pi=phosphate_c).named("rab5b_entry")
parts: tuple[Component, ...] = (access, route, route_b)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (inactive, engaged, primed, inactive_b, engaged_b, primed_b)
}
