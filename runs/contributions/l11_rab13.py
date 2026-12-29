"""Muscle-like pulse of preloaded RAB13 with available MICAL-L2–ACTN4.

At fixed mobile GLUT4 compare GTP-loaded and GDP-loaded pulses. Count
peripheral cargo in both switch and GLUT4 totals. Each reset forms Pi
and retains GDP. Follow existing surface GLUT4 and glucose exchange.
Vary DENND2B supply to allow reuse after reset. Count the nucleotide-
free intermediate with Rab13 and GEF. Each productive exchange releases
one GDP and takes one GTP, including after aborted cargo transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_trarg1 import mobile, held
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dennd5a import RabThirtyNineExchange
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalExchange(RabThirtyNineExchange):
    source = (
        "R-HSA-8876615 PMID 25713415 cortical DENND2B exchange on "
        "Rab13. Transfer this activity to the GLUT4 context conditionally. "
        "Assume membrane-accessible GDP-Rab after GDI release. Borrow "
        "DENND5A two-stage 1 T unit encounters and 2/T free access. "
        "PMID 35579278 EV2 Table 3 row 4555 hepatocyte 160000 total "
        "copies do not resolve muscle localization, ploidy or U."
    )


class CorticalCapture(Component):
    source = (
        "P51153 RHEA:19669 and PMC4694764 muscle cell evidence for "
        "GLUT4 localization via insulin-activated Rab13, MICAL-L2 and "
        "ACTN4. Assume abundant effectors and one preloaded switch per "
        "vesicle equivalent. Hypothesize handoff to free exocyst before "
        "SNARE pairing. Reset on handoff or abort, optional exchange "
        "via DENND2B. Borrow l01_rhoq association and reset scales "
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
                        exocyst=free, tethered=held, pi=phosphate_c).named("rab13_corticalcapture")
gef = cell.stock(cytosol, "cortical_dennd2b", U)
empty = cell.stock(cytosol, "nucleotide_free_rab13_dennd2b", U)
parts: tuple[Component, ...] = (
    route,
    CorticalExchange(gef=gef, resting=inactive, empty=empty, active=active, gdp=gdp, gtp=gtp).named("rab13_corticalexchange"),
    synthesis(gef, 0 * U / T, source="Optional cortical GEF cohort."),
    degradation(gef, 0.1 / T, source="Borrow DENND5A 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, inactive, captured, gef, empty)}
