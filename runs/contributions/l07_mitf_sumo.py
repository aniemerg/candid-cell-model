"""MITF-M SUMO1 selectively reduces the multisite TRPM1 increment.

R-HSA-3232162 and PMID 15507434, human TRPM1 promoter constructs.
Resolve a single sentinel SUMO1 per competent dimer. Preserve DNA
binding, free lifetime and single-site PMEL activity. Ignore coincident
phosphorylation and acetylation for this pulse. Select PIAS3.

Approximate three equal independent TRPM1 sites at rapid equilibrium
without appreciable depletion of dimers. Single-site output follows
mean occupancy. Add synergy only for at least two untagged occupants,
probability 3p²−2p³. Maximum combined background Pol II weight 0.001 U.
Effective channel supply includes translation, assembly, surface
arrival and permissive gating. Compare bath calcium entry through
l11_trpm1 at matched MITF-M with and without charged UBC9.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, external, flow, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l05_mitf as m, l11_trpm1 as channel, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_hnrnpc import PoreSumoylation, protease
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_nr5a1 import pias3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MitfSumo(PoreSumoylation):
    source = "Borrow PIAS1 scale for PIAS3 and assume rapid access to pooled pore editing."


class Trpm1Expression(Component):
    source = (
        "PMID 15507434. Assume 1 U half occupancy and equal possible "
        "single-site and cooperative contributions. Borrow 4 T message "
        "lifetime. Assume 0.25 conducting units per message per T, "
        "lumping four subunits at one chain per message per T."
    )
    plain: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    weight = parameter(0.0005 * U, nonnegative=True)
    decay = parameter(0.25 / T, nonnegative=True)
    output = parameter(0.25 / T, nonnegative=True)
    _total = plain + tagged
    _p = plain / (1 * U + _total)
    _response = _total / (1 * U + _total) + _p * _p * (3 - 2 * _p)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * weight * _response / (actb + aldh2 + 1 * U),
                   publish_total=True)
    lose = flow(source=message, target=external("rna_fragments"), rate=decay * message)
    deliver = control(target=supply, replace=supply.baseline + output * message)


tagged = cell.stock(nucleus, "sumo1_mitf_m", U)
bound = cell.stock(nucleus, "pmel_sumo1_mitf_m", U)
message = cell.stock(cytosol, "trpm1_mrna", U)
parts: tuple[Component, ...] = (
    MitfSumo(ligase=pias3, protease=protease, client=m.free, tagged=tagged,
             donor=charged, e2=free, sumo=released),
    RemodelerAccess(pool=tagged).named("sumo_mitf_access"),
    m.PmelBinding(factor=tagged, vacant=m.vacant, bound=bound).named("pmel_sumo_mitf"),
    m.PmelOutput(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                 actb=tx.actb_available, aldh2=tx.aldh2_available, rna=m.rna).named("pmel_sumo_output"),
    degradation(tagged, 0.1 / T, source="Match free MITF lifetime. Tag leaves with fragments."),
    Trpm1Expression(plain=m.free, tagged=tagged, productive=ac.productive, actb=tx.actb_available,
                    aldh2=tx.aldh2_available, message=message, supply=channel.supply.produce),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, bound: 0 * U, message: 0 * U}
