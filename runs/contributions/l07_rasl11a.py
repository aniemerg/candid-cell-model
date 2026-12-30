"""Nucleolar RasL11a and the SL1:UBTF Pol I initiation cohort.

Q6T310 and PMID 20168301. Mammalian chromatin association with UBF
and pre-rRNA abundance changes support an optional facilitation term.
Place it at promoter clearance as one hypothesis. The measurements
do not resolve initiation versus elongation or nucleotide dependence.
Keep effective GTP turnover independent of actual promoter passage.
There is no fixed energetic cost per transcript.

At matched loaded promoter compare 0 and 1 U competent nuclear factor.
An extra clearance returns one ready promoter and moves the same Pol I
to productive. Compare downstream 47S release and GTP available to NME1
exchange. Free + engaged + productive Pol I is unchanged by this route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sl1 import pic, productive, sl1_ready
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class RasL11a(Component):
    source = (
        "RHEA:19669 by similarity only. Lump rapid nucleotide exchange "
        "and hydrolysis, with buffered water and protons. Assume 0.1/T "
        "capacity at saturating GTP and rapid nuclear exchange. Additional "
        "clearance capped at half basal SL1 1/T. Both midpoints assumed 1 U."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(0.1 / T, nonnegative=True)
    boost = parameter(0.5 / T, nonnegative=True)
    turnover = cycle(rate=hydrolysis * enzyme * gtp / (gtp + 1 * U),
                     per_cycle=[move(1, gtp, gdp), form(1, pi)], publish_extent=True)
    clear = cycle(rate=boost * occupied * enzyme / (enzyme + 1 * U),
                  per_cycle=[move(1, occupied, moving), form(1, ready)], publish_extent=True)


active = cell.stock(nucleus, "competent_nucleolar_rasl11a", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    RasL11a(enzyme=active, occupied=pic, ready=sl1_ready, moving=productive,
            gtp=gtp, gdp=gdp, pi=phosphate_c),
    RemodelerAccess(pool=pic).named("pol_i_initiation_access"),
    pt.synthesis(active, 0 * U / T, source="Optional nucleolar RasL11a pulse."),
    pt.degradation(active, 0.1 / T, source="Assume 10 T mean lifetime for accessible factor."),
)


# RASL11A (UniProt Q6T310, RHEA:19669) supplies the nucleus pool read by RasL11a.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RASL11A", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
