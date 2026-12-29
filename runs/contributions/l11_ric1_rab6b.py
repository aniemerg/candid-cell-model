"""Neuronal TGN carrier pulse. Compare ELKS1 capture and Rab6A
activation at fixed free RIC1:RGP1 with and without GDP-Rab6B input.
Add precursor, docked, loaded and moving to l12_rab6b's carrier total.
Docked retains one dimer, moving one kinesin. The first two carry GDP,
the latter two GTP. Deposition still releases phosphate only downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_syne4 import mobile as kinesin
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ric1 import gef
from runs.contributions.l12_rab6b import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuronalExport(Component):
    source = (
        "R-HSA-8876193 Q9NRW1. Extend human Rab6A evidence PMC3516758 "
        "to Rab6B after GDI release. Assume l11_ric1 encounter rates "
        "and protected complexes. PMID 32521280 mouse neuronal ELKS1 "
        "capture. Extrapolate kinesin-1 transport of Rab6 carriers "
        "(PMC7710357) to this axonal cohort with sufficient adaptors. "
        "Use KIF1A track and timing scales, one lumped ATP per trip "
        "including motor recycling and buffered water."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=recruit * enzyme * precursor,
                 per_cycle=[move(1, precursor, docked), spend(1, enzyme)])
    activate = cycle(rate=exchange * docked * donor,
                     per_cycle=[move(1, docked, loaded), form(1, enzyme), move(1, donor, displaced)],
                     publish_extent=True)
    dispatch = cycle(rate=capture * motor * loaded,
                     per_cycle=[move(1, loaded, moving), spend(1, motor)])
    arrive = cycle(rate=travel * moving * atp * track / (track + 1 * U),
                   per_cycle=[move(1, moving, terminal), form(1, motor),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


precursor, docked, loaded, moving = (
    cell.stock(cytosol, "tgn_rab6b_" + state, U)
    for state in ("gdp", "gdp_ric1_rgp1", "gtp", "gtp_kinesin")
)
route = NeuronalExport(enzyme=gef, precursor=precursor, docked=docked, loaded=loaded,
                       moving=moving, terminal=mobile, donor=gtp, displaced=gdp,
                       motor=kinesin, track=polymer, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, docked, loaded, moving)}
