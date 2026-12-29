"""At fixed resting Rab6A compare activation and BICD2 engagement
when varying the Golgi Rab33B-GTP pulse. Count bound once as RIC1,
RGP1 and GTP-Rab33B. Handoff retains Rab6A-GDP for l11_ric1 exchange.
Track Golgi and phagophore Rab33B as distinct local populations.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ric1 import gef, resting, recruited
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabCascade(Component):
    source = (
        "R-HSA-8847887 PMID 23091056 GTP-Rab33B recognition by "
        "RIC1-RGP1. Assume one free heterodimer can sample medial "
        "Golgi and encounter Rab6A at a maturing cisterna. Release "
        "Rab33B on handoff without assigning catalytic enhancement. "
        "Use RIC1 1 T unit encounter, 2 T spontaneous dwell and 2/T "
        "access. Fixed Rab pulse with 0.25/T free hydrolysis as for "
        "phagophore Rab33B. Buffer water and H+. PMID 35579278 EV2 "
        "Table 3 row 8889 total 79100 copies per hepatocyte does not "
        "specify Golgi GTP fraction, ploidy or U conversion."
    )
    rab: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    switch = share(rab, capacity=limit * rab, grant=proportional)
    exits = share(bound, capacity=limit * bound, grant=proportional)
    substrate = share(resting, capacity=limit * resting, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=binding * rab * gef, per_cycle=[move(1, rab, bound), spend(1, gef)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, rab), form(1, gef)])
    handoff = cycle(rate=transfer * bound * resting,
                    per_cycle=[move(1, bound, rab), move(1, resting, recruited)], publish_extent=True)
    hydrolyze = cycle(rate=reset * rab, per_cycle=[move(1, rab, spent), form(1, phosphate)])


active = cell.stock(cytosol, "medial_golgi_rab33b_gtp", U)
spent = cell.stock(cytosol, "medial_golgi_rab33b_gdp", U)
bound = cell.stock(cytosol, "golgi_rab33b_gtp_ric1_rgp1", U)
parts: tuple[Component, ...] = (
    RabCascade(rab=active, spent=spent, phosphate=phosphate_c, gef=gef,
               bound=bound, resting=resting, recruited=recruited),
)
start: dict[Stock, Quantity] = {active: 0 * U, spent: 0 * U, bound: 0 * U}
