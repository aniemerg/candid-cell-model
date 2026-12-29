"""Reactome R-HSA-170825. GKRP retention and export of free hepatic
glucokinase in heterologous cells (PMID 10601273). Start from a pulse
of released GCK1. Export feeds G6P to GPI and the oxidative branch.

MAR04973. In a GLUT1-positive hepatic pulse, compare G6P production
and PMM2 substrate as bath mannose rises. Use free mannose rather
than GDP-mannose. Surface transport conserves this hexose across
the bath and cytosol. P35557 GCK transfers one ATP phosphate onto
each trapped hexose. Both products enter the existing MPI network.

MAR04996. PMID 12750891 oocyte GLUT1 glucosamine and glucose
Km were similar, with 3–4-fold lower glucosamine Vmax. Use the
same half scale and 1/3.5 turnover for free glucosamine. Compare
HK1 trapping and GNPDA1 supply in a GLUT1-expressing nonhepatic
pulse with GCK absent. Account for nitrogen in both glucosamine
pools, phosphorylated amino sugar and deamination products.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_glucosamine import sugar
from runs.contributions.l08_glut1 import carrier, outside, downhill
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mpi import six
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HepaticGlucokinase(Component):
    source = (
        "PMC3294010 reviews mammalian GCK cooperativity. Approximate "
        "the glucose Hill slope by 2 and assume 1 U midpoint. Use 1/T "
        "saturated turnover, 0.5 U ATP midpoint as for PFKL, and 1 T "
        "export at full pore abundance. No concentration calibration."
    )
    released: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transit = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    export = flow(source=released, target=active, rate=transit * released * (pore + primed),
                  publish_total=True)
    mannose: Stock = reads_amount(U)
    man6p: Stock = reads_amount(U)
    # PMC6435959, mammalian GCK mannose S0.5 about twice glucose.
    # Match Hill slopes and assume mutually exclusive binding.
    _glu = substrate * substrate / (1 * U * U)
    _man = mannose * mannose / (4 * U * U)
    _occupancy = _glu / (1 + _glu + _man)
    trap_man = cycle(rate=turnover * active * _man / (1 + _glu + _man) * atp / (atp + 0.5 * U),
                     per_cycle=[move(1, mannose, man6p), move(1, atp, adp)], publish_extent=True)
    trap = cycle(rate=turnover * active * _occupancy * atp / (atp + 0.5 * U),
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


class MannoseExchange(Component):
    source = (
        "Human-GEM MAR04973 GLUT1 substrate assignment. Restrict "
        "mannose to the fraction free of glucose at reference l08_glut1 "
        "kinetics. Assume equal effective volumes and glucose-like "
        "1.32 U midpoint, uncertain for mannose."
    )
    sites: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    mi: Stock = reads_amount(U)
    mo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1.32 * U, within=(0.001, 1000))
    _free = sites * (1.32 * U) / (1.32 * U + gi + go)
    _scale = turnover * _free / (half + mi + mo + ai + ao)
    take_glcn = flow(source=ao, target=ai, rate=_scale * downhill.of(ao, ai) / 3.5, publish_total=True)
    send_glcn = flow(source=ai, target=ao, rate=_scale * downhill.of(ai, ao) / 3.5, publish_total=True)
    uptake = flow(source=mo, target=mi, rate=_scale * downhill.of(mo, mi), publish_total=True)
    release = flow(source=mi, target=mo, rate=_scale * downhill.of(mi, mo), publish_total=True)


glcn_out = cell.stock(cytosol, "outside_glucosamine", U)
mannose = cell.stock(cytosol, "mannose", U)
bath = cell.stock(cytosol, "outside_mannose", U)
released = cell.stock(nucleus, "released_hepatic_gck1", U)
active = cell.stock(cytosol, "active_hepatic_gck1", U)
route = HepaticGlucokinase(released=released, active=active, pore=resident, primed=primed,
                           substrate=glucose, product=g6p, atp=atp_c, adp=adp_c,
                           mannose=mannose, man6p=six)
parts: tuple[Component, ...] = (
    route, MannoseExchange(sites=carrier, gi=glucose, go=outside, mi=mannose, mo=bath,
                           ai=sugar, ao=glcn_out),
    Access(pool=mannose).named("cytosolic_mannose_access"),
    synthesis(active, 0 * U / T, source="No new translation during hepatic redistribution."),
    degradation(active, 0.02 / T, source="Assume 50 T active lifetime, long compared with export."),
)
start: dict[Stock, Quantity] = {released: 0 * U, active: 0 * U, mannose: 0 * U, bath: 0 * U, glcn_out: 0 * U}
