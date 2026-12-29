"""AMPK and 14-3-3 change TBC1D1 access to GLUT4-associated Rab10.

In a muscle-like pulse vary YWHAG at fixed AMPK and compare free
Rab10-GTP and GLUT4 delivery. Count one phosphate per marked or bound
GAP, one dimer per complex. Each Rab10 reset releases an additional Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_mitf_ywha import AdapterBinding, gamma, eta
from runs.contributions.l10_alpha2 import active as ampk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dennd4c import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VesicleAccess(Component):
    source = (
        "R-HSA-1454689 PMID 20837646 human S237. PMC6240868 full-length "
        "TBC1D1 retains GAP activity in vitro, phosphorylation weakens "
        "IRAP association. Model limiting local access only for unmarked "
        "GAP and assume dimer protection from phosphatase. Borrow Rab10 "
        "unit-input exchange scale for GAP and marking, 2 T phosphatase "
        "delay, shared preassembled gamma or eta dimers. Liver counts "
        "do not set muscle pools. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    free_access = share(local, capacity=limit * local, grant=proportional)
    choice = share(marked, capacity=limit * marked, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * local * atp,
                 per_cycle=[move(1, local, marked), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=recovery * marked, per_cycle=[move(1, marked, local), form(1, pi)])
    reset = cycle(rate=activity * local * rab,
                  per_cycle=[move(1, rab, inactive), form(1, pi)], publish_extent=True)


class PhosphoCapture(AdapterBinding):
    source = "Assume one pS237-TBC1D1 per dimer and borrow MITF 1/T unit binding and 2 T residence."


local, marked, bound_g, bound_h = (
    cell.stock(cytosol, name, U) for name in (
        "vesicle_tbc1d1", "tbc1d1_p237", "tbc1d1_p237_ywhag", "tbc1d1_p237_ywhah",
    )
)
parts: tuple[Component, ...] = (
    VesicleAccess(kinase=ampk, local=local, marked=marked, rab=active, inactive=resting,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
    PhosphoCapture(factor=marked, vacant=gamma, bound=bound_g).named("tbc1d1_gamma"),
    PhosphoCapture(factor=marked, vacant=eta, bound=bound_h).named("tbc1d1_eta"),
    synthesis(local, 0 * U / T, source="Optional muscle GAP pulse."),
    degradation(local, 0.1 / T, source="Borrow free EPI64 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (local, marked, bound_g, bound_h)}
