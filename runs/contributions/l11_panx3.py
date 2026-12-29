"""Purinergic control of PANX3-mediated ER calcium release.

During an osteoblast-like pulse vary ENTPD2 at fixed active AKT1.
Compare ER depletion and SERCA2b reuptake. Surface ATP exits intact
and ER calcium enters cytosol. ATP sensing does not consume ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_tmem64 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OsteoblastRelease(Component):
    source = (
        "Q96QZ0 RHEA:29671 PMID 21690309 mouse osteogenic cell studies "
        "support surface ATP release and purinergic PI3K/Akt-dependent "
        "ER Ca release. Assume fixed competent pore populations with "
        "outward drive. External ATP proxies local receptor recruitment "
        "of available AKT1, no direct ATP binding to ER channel implied. "
        "Assume independent 1 U midpoints and rapid signaling. Borrow "
        "PANX2 and TMCO1 unit permeabilities. Omit intercellular coupling."
    )
    surface: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    reservoir: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    purine = parameter(0.1 / (U * T), nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    _gate = signal / (1 * U + signal) * kinase / (1 * U + kinase)
    release = flow(source=donor, target=signal, rate=purine * surface * donor, publish_total=True)
    discharge = flow(source=reservoir, target=cyt, rate=permeability * er * reservoir * _gate,
                     publish_total=True)


surface = cell.stock(cytosol, "surface_panx3_pores", U)
er = cell.stock(cytosol, "er_panx3_pores", U)
parts: tuple[Component, ...] = (
    OsteoblastRelease(surface=surface, er=er, donor=atp_c, signal=atp, kinase=akt, reservoir=stored, cyt=calcium),
    *(part for pores in (surface, er) for part in (
        synthesis(pores, 0 * U / T, source="Optional prelocalized osteoblast cohort."),
        degradation(pores, 0.1 / T, source="Borrow PANX2 pore lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {surface: 0 * U, er: 0 * U}
