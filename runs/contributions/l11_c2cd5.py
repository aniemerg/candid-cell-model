"""Phosphorylated CDP138 assists fusion of exocyst-tethered GLUT4.

At fixed tethering and calcium vary active AKT2 and follow surface
glucose uptake and NSF demand. Primed retains one GLUT4 load, one
exocyst and one pS197-CDP138. Only fusion converts a ready SNARE set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_trarg1 import held, surface
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_exocyst import free, ready, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FusionAssistance(Component):
    source = (
        "R-HSA-5260201 PMID 21907143 adipocyte imaging and Akt2 assays "
        "support C2CD5 S197 and calcium-dependent insertion. Assume rapid "
        "nondepleting Ca binding at 1 U midpoint, one C2CD5 per engaged "
        "load. Borrow AMPK marking scale and 2 T effective phosphatase "
        "delay. Test twice basal fusion hazard for primed cargo, 2/T "
        "capture and 4/T access allowing both routes at unit inputs."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    proteins = share(substrate, capacity=limit * substrate, grant=proportional)
    candidates = share(marked, capacity=limit * marked, grant=proportional)
    loads = share(cargo, capacity=limit * cargo, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    fusion = parameter(4 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, substrate), form(1, pi)])
    capture = cycle(rate=binding * marked * cargo * signal / (1 * U + signal),
                    per_cycle=[move(1, cargo, primed), spend(1, marked)])
    fuse = cycle(rate=fusion * primed * snare,
                 per_cycle=[move(1, primed, delivered), form(1, site), form(1, marked), move(1, snare, spent)],
                 publish_extent=True)


akt2, substrate, marked, primed = (
    cell.stock(cytosol, name, U) for name in (
        "active_akt2", "available_c2cd5", "c2cd5_ps197", "c2cd5_primed_glut4_exocyst",
    )
)
parts: tuple[Component, ...] = (
    FusionAssistance(kinase=akt2, substrate=substrate, marked=marked, signal=calcium, cargo=held,
                     primed=primed, site=free, delivered=surface, snare=ready, spent=cis,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(substrate, 0 * U / T, source="Optional adipocyte C2CD5 pulse."),
    degradation(substrate, 0.1 / T, source="Assume 10 T free lifetime as for AS160."),
    degradation(akt2, 0.1 / T, source="Assume 10 T active lifetime as for AS160."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (akt2, substrate, marked, primed)}
